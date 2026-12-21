# Step 05, one comparison per run: pseudobulk per donor and DE cell type, limma-voom per DE cell type, the comparison's case
# arm against its control arm, with Hedges' g and its variance per gene.
# - Units: one pseudobulk per donor and DE cell type, at least 10 cells and 1,000 counts; at least 3 donors per group.
# - Genes: every gene of the cohort (not only the genes shared by the tissue's cohorts), edgeR::filterByExpr with the design.
# - Model: ~ sex + condition (sex dropped when it has one level), TMM, voom, lmFit, eBayes; moderated t, BH within cell type.
# - Hedges' g and its variance: lib/gsema_g.py.
# Usage: python 05_differential_expression.py <comparison>   (ATLAS_RUN=<folder of 02_integration.py>, default 02_integration)
#        (a comparison of pipeline_py/inputs/comparisons.tsv, its donors and arms in inputs/comparison_donors.tsv;
#        DE_DESIGN_AGE=1 and DE_DESIGN_SMOKING=1 run the sensitivity designs ~ sex + age + condition and
#        ~ sex + current_smoking + condition into 05_differential_expression_age/ and _smoking/; a comparison whose donors lack
#        the covariate, or (smoking) has fewer than 3 current or 3 non-current smokers, writes not_run.txt instead)
# Input: $PIPELINE_OUT/py/datasets/<cohort>/01_quality_control/samples/*.h5ad (X: the corrected counts of every gene of
#        the cohort), $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/atlas.h5ad (obs only: donor_id, condition, in_contrast,
#        inferred_sex), 03_annotation/cells_manual_annotation.tsv.gz (manual labels),
#        $PIPELINE_OUT/input/<cohort>/donors.tsv (age, for the age check)
# Output: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/05_differential_expression/<comparison>/
#   de_<cell type>.tsv and de_all_cell_types.tsv (limma-voom per gene: ave_expr, log_fc, lfcSE (limma's moderated SE),
#   stat (moderated t), df_total, p_value, adj_p_value (topTable's BH within the cell type), g and g_var (Hedges' g and its
#   variance for this comparison alone, eq. 5 with gbar = g)), units.tsv (every pseudobulk unit: cells, counts, kept),
#   cell_types.tsv (per DE cell type: units per group, tested or why not, design, genes kept), age_check.tsv,
#   figures/*.png

import warnings

warnings.filterwarnings("ignore")

import os  # run folder
import sys  # the comparison on the command line

import anndata as ad  # the cohort's step 01 samples and the atlas's cell table
import decoupler as dc
import h5py
import matplotlib  # plots are written to files

matplotlib.use("Agg")
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats  # age check

from lib.config import AGE_FILES, DATASETS, INPUT_ROOT, OUT_ROOT, comparison_donors, comparisons, dataset_dir, de_cell_type, log, save_figure
import rpy2.robjects as ro  # edgeR::filterByExpr and limma
from rpy2.robjects import numpy2ri, pandas2ri
from rpy2.robjects.conversion import localconverter

ro.r("suppressMessages({library(edgeR); library(limma)})")
from lib.gsema_g import g_variance, hedges_g  # Hedges' g


COMPARISON = sys.argv[1]  # one comparison per run
CMP = comparisons().set_index("comparison")
if COMPARISON not in CMP.index:
    sys.exit(f"comparison {COMPARISON} is not in pipeline_py/inputs/comparisons.tsv")
COHORT = CMP.cohort[COMPARISON]  # the comparison's cohort
TISSUE = DATASETS.set_index("dataset").tissue[COHORT]  # its tissue's atlas
ARMS = comparison_donors(COMPARISON).set_index("donor_id")  # the comparison's donors by arm
CASE, CONTROL = "copd", "healthy"  # the conditions of step 00
MIN_DONORS = 3  # at least 3 donors per group in a DE cell type
run = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
# sensitivity analysis only: DE_DESIGN_AGE=1 fits ~ sex + age + condition and writes to 05_differential_expression_age/,
# which the main mode of step 06 does not read
AGE_IN_DESIGN = os.environ.get("DE_DESIGN_AGE", "") == "1"
SMOKING_IN_DESIGN = os.environ.get("DE_DESIGN_SMOKING", "") == "1"  # smoking sensitivity analysis
SENS = "_age" if AGE_IN_DESIGN else "_smoking" if SMOKING_IN_DESIGN else ""
out = run / f"05_differential_expression{SENS}" / COMPARISON
fig = out / "figures"
out.mkdir(parents=True, exist_ok=True)


def safe(name):  # cell-type names as file names
    return "".join(c if c.isalnum() or c in "-." else "_" for c in str(name))


# the counts are the cohort's corrected counts of step 01 (X of its per-sample files, every gene of the cohort; the atlas
# holds only the genes shared by the tissue's cohorts), with the atlas's cell table (donor, condition, contrast flag, sex).
# Only the comparison's donors and each label's DE cell type; cells with no DE cell type (unlabelled, blood "Platelet
# complexes", lung labels outside the HLCA) are not used
with h5py.File(run / "atlas.h5ad", "r") as f:
    obs = ad.io.read_elem(f["obs"])
obs = obs[(obs.dataset == COHORT) & obs.in_contrast.astype(bool) & obs.condition.isin([CASE, CONTROL])]
obs = obs[obs.donor_id.astype(str).isin(ARMS.index)].copy()  # the comparison's donors, with the
obs["condition"] = obs.donor_id.astype(str).map(ARMS.arm).map({"case": CASE, "control": CONTROL}).values  # arms coded as CASE and CONTROL
adata = ad.concat([ad.read_h5ad(p) for p in sorted((dataset_dir(COHORT, "01_quality_control") / "samples").glob("*.h5ad"))],
                  merge="same")  # the cohort's samples share their genes
adata.obs_names = COHORT + ":" + adata.obs_names  # the atlas's cell names
missing = obs.index.difference(adata.obs_names)  # every atlas cell of the cohort is in step 01
if len(missing):
    sys.exit(f"{COHORT}: {len(missing)} atlas cells not in the step 01 samples")
adata = adata[obs.index].copy()  # the atlas's cells of the contrast, in its order
adata.obs = obs[["donor_id", "condition", "inferred_sex"]].copy()
adata.layers["counts"] = adata.X  # X of step 01, the corrected counts
for k in [k for k in adata.layers if k != "counts"]:  # one counts layer only
    del adata.layers[k]
adata.X = None  # memory
labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
adata.obs["label"] = labels["manual_celltype_annotation"].reindex(adata.obs_names)  # the manual label
adata.obs["cell_type"] = de_cell_type(TISSUE, adata.obs["label"]).values  # its DE cell type
adata = adata[adata.obs["cell_type"].notna()].copy()
adata.obs["sex"] = adata.obs["inferred_sex"].astype(str)  # inferred sex as the design covariate
adata.obs["condition"] = adata.obs["condition"].astype(str)  # plain strings for the design
log(f"{COHORT} ({TISSUE}): {adata.n_obs} cells with a DE cell type, {adata.obs['cell_type'].nunique()} DE cell types, "
    f"{adata.obs['donor_id'].nunique()} donors")

# age is not in the design; whether it differs between the two arms is reported
donors = pd.read_csv(INPUT_ROOT / COHORT / "donors.tsv", sep="\t", dtype=str).drop_duplicates("donor_id").set_index("donor_id")
dn = adata.obs[["donor_id", "condition"]].drop_duplicates().set_index("donor_id")
if COHORT in AGE_FILES:  # age recorded outside step 00 (Adams2020: Table S1 of the article)
    f = AGE_FILES[COHORT]
    donors = pd.read_csv(f["path"], sep="\t", comment="#", dtype=str).set_index(f["donor_column"]).rename(columns={f["age_column"]: "age"})
dn["age"] = pd.to_numeric(donors.age, errors="coerce").reindex(dn.index) if "age" in donors else np.nan
ages = {c: dn.age[(dn.condition == c) & dn.age.notna()] for c in (CASE, CONTROL)}
known = all(len(v) == (dn.condition == c).sum() and len(v) for c, v in ages.items())
pd.DataFrame([{
    "cohort": COHORT, "donors_copd": int((dn.condition == CASE).sum()), "donors_control": int((dn.condition == CONTROL).sum()),
    "age_known": "all donors" if known else f"{int(dn.age.notna().sum())} of {len(dn)} donors",
    "median_age_copd": ages[CASE].median() if len(ages[CASE]) else np.nan,
    "median_age_control": ages[CONTROL].median() if len(ages[CONTROL]) else np.nan,
    "wilcoxon_p": stats.mannwhitneyu(ages[CASE], ages[CONTROL]).pvalue if len(ages[CASE]) and len(ages[CONTROL]) else np.nan,
}]).to_csv(out / "age_check.tsv", sep="\t", index=False)

def not_run(why):  # a sensitivity design that cannot be fitted for this comparison
    (out / "not_run.txt").write_text(why + "\n"); log(f"{COMPARISON}: not run ({why})"); sys.exit(0)


if AGE_IN_DESIGN:  # sensitivity analysis, age in decades, centred on the comparison's donors
    if dn.age.isna().any():
        not_run(f"DE_DESIGN_AGE=1 needs every donor's age ({int(dn.age.isna().sum())} missing)")
    adata.obs["age"] = ((dn.age - dn.age.mean()) / 10).reindex(adata.obs["donor_id"].astype(str)).values
if SMOKING_IN_DESIGN:  # sensitivity analysis, current smoking linked to the donor
    sm = ARMS.current_smoking.reindex(dn.index)
    if (sm == "").any() or (sm == "current").sum() < 3 or (sm == "not_current").sum() < 3:
        not_run(f"DE_DESIGN_SMOKING=1 needs current smoking linked to every donor and at least 3 current and 3 non-current smokers "
                f"({int((sm == 'current').sum())} current, {int((sm == 'not_current').sum())} not current, {int((sm == '').sum())} not linked)")
    adata.obs["current_smoking"] = sm.reindex(adata.obs["donor_id"].astype(str)).values
# one pseudobulk sample per donor
adata.obs["sample"] = pd.Categorical(adata.obs["donor_id"].astype(str))

adata_pb = dc.pp.pseudobulk(
    adata, sample_col="sample",
    groups_col="cell_type",
    layer="counts",
    mode="sum"
)
del adata  # memory
if AGE_IN_DESIGN:  # pseudobulk returns every obs column as a category; age back to numeric,
    adata_pb.obs["age"] = adata_pb.obs["age"].astype(float)  # otherwise the design fits one level per distinct age
units = adata_pb.obs[["sample", "cell_type", "condition", "sex", "psbulk_cells", "psbulk_counts"]].copy()  # every unit, with whether it passes the filter below

dc.pl.filter_samples(
    adata=adata_pb,
    groupby=["condition", "cell_type"],
    min_cells=10,
    min_counts=1000,
    figsize=(5, 8),
)
save_figure(fig, "filter_samples.png")

dc.pp.filter_samples(adata_pb, min_cells=10,min_counts=1000)
units["kept"] = units.index.isin(adata_pb.obs_names)
units.to_csv(out / "units.tsv", sep="\t")

dc.pl.obsbar(adata=adata_pb, y="cell_type", hue="condition", figsize=(6, 3))
save_figure(fig, "obsbar_cell_type.png")

adata_pb.layers['counts'] = adata_pb.X.copy()

sc.pp.normalize_total(adata_pb, target_sum=1e6)
sc.pp.log1p(adata_pb)
sc.pp.scale(adata_pb, max_value=10)
sc.tl.pca(adata_pb)

dc.pp.swap_layer(adata=adata_pb, key="counts", inplace=True)

adata_pb.obs["psbulk_counts_log"] = np.log(adata_pb.obs["psbulk_counts"])
adata_pb.obs["psbulk_cells_log"] = np.log(adata_pb.obs["psbulk_cells"])

dc.tl.rankby_obsm(adata_pb, key="X_pca",  # obs columns with at least two levels only (exploratory, no
                  obs_keys=[c for c in adata_pb.obs.columns if adata_pb.obs[c].nunique() >= 2])  # effect on the DE): within a contrast "disease" has one level, and ANOVA needs two groups
sc.pl.pca_variance_ratio(adata_pb, show=False)
save_figure(fig, "pca_variance_ratio.png")
f = dc.pl.obsm(
    adata=adata_pb,
    return_fig=True,
    nvar=5,
    titles=["PC scores", "Adjusted p-values"],
    figsize=(10, 5)
)
save_figure(fig, "pca_covariates.png", f)

adata_pb.obs = adata_pb.obs.sort_index(axis=1)
covariates = [c for c in ["condition", "sex", "cell_type", "psbulk_counts_log", "psbulk_cells_log"] if c in adata_pb.obs]  # the design covariates and pseudobulk size
sc.pl.pca(adata_pb, color=covariates, ncols=2, size=300, show=False)
save_figure(fig, "pca.png")

results, summary = [], []  # one result table per cell type, also written together, and why each was or was not tested
for cell_type in sorted(adata_pb.obs["cell_type"].unique()):
    adata_ct = adata_pb[adata_pb.obs["cell_type"] == cell_type].copy()
    n = adata_ct.obs["condition"].value_counts()  # a contrast needs donors of both conditions
    row = {"cell_type": cell_type, "units_copd": int(n.get(CASE, 0)), "units_control": int(n.get(CONTROL, 0))}
    if n.get(CASE, 0) < MIN_DONORS or n.get(CONTROL, 0) < MIN_DONORS:
        log(f"  {cell_type}: skipped ({n.get(CASE, 0)} {CASE}, {n.get(CONTROL, 0)} {CONTROL} pseudobulk samples)")
        summary.append({**row, "tested": False, "reason": f"fewer than {MIN_DONORS} donors in a group"})
        continue
    ct_fig = fig / safe(cell_type)  # per-cell-type figures

    dc.pl.filter_by_prop(
        adata=adata_ct,
        min_prop=0.1,
        min_smpls=2,
    )
    save_figure(ct_fig, "filter_by_prop.png")

    # edgeR::filterByExpr with design = model.matrix(~ sex + condition), the model fitted below: with covariates the minimum
    # sample size comes from the design, not from the smallest group
    COV = ["age"] if AGE_IN_DESIGN else ["current_smoking"] if SMOKING_IN_DESIGN else []  # sensitivity covariate
    if COV and adata_ct.obs[COV[0]].nunique() < 2:  # a sensitivity covariate constant in this cell type
        summary.append({**row, "tested": False, "reason": f"{COV[0]} constant in this cell type"})
        continue
    terms_ct = [c for c in ["sex"] if adata_ct.obs[c].nunique() > 1] + COV + ["condition"]  # age or smoking only in the sensitivity analyses
    counts_ct = adata_ct.X.toarray() if hasattr(adata_ct.X, "toarray") else np.asarray(adata_ct.X)
    with localconverter(ro.default_converter + numpy2ri.converter + pandas2ri.converter):
        ro.globalenv["y"] = counts_ct.T.astype(float)  # genes x samples, as edgeR expects
        ro.globalenv["md"] = adata_ct.obs[terms_ct].astype({t: str for t in terms_ct if t != "age"}).reset_index(drop=True)  # age numeric
    ro.r(f"design <- model.matrix(~ {' + '.join(terms_ct)}, data = md); "
         "keep <- filterByExpr(y, design = design, min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7); "
         "mss <- 1 / max(hat(design))")
    keep = np.asarray(ro.r("keep"), dtype=bool)
    log(f"  {cell_type}: edgeR MinSampleSize {float(ro.r('mss')[0]):.1f}, {int(keep.sum())} genes kept by filterByExpr")
    adata_ct = adata_ct[:, keep].copy()
    dc.pp.filter_by_prop(
        adata=adata_ct,
        min_prop=0.1,
        min_smpls=2,
    )
    log(f"  {cell_type}: {adata_ct.n_vars} genes after filter_by_prop")

    # design ~ sex + condition; sex is dropped when it has one level in this cell type, since it cannot be estimated
    terms = [c for c in ["sex"] if adata_ct.obs[c].nunique() > 1] + COV + ["condition"]  # age or smoking only in the sensitivity analyses
    design = "~ " + " + ".join(terms)

    # limma-voom: TMM normalisation, voom, lmFit, eBayes, the condition coefficient (copd against healthy). Kept per gene: logFC,
    # limma's moderated SE (stdev.unscaled x sqrt(s2.post), logFC / t), the moderated t, df.total, P.Value and topTable's
    # adj.P.Val (BH over the genes of the cell type)
    counts_ct = adata_ct.X.toarray() if hasattr(adata_ct.X, "toarray") else np.asarray(adata_ct.X)
    with localconverter(ro.default_converter + numpy2ri.converter + pandas2ri.converter):
        ro.globalenv["y"] = counts_ct.T.astype(float)                       # genes x samples, as limma expects
        ro.globalenv["md"] = adata_ct.obs[terms].astype({t: str for t in terms if t != "age"}).reset_index(drop=True)  # age numeric
        ro.globalenv["genes"] = np.array(adata_ct.var_names, dtype=str)
    fit_r = f'''
      rownames(y) <- genes
      md$condition <- relevel(factor(md$condition), ref = "{CONTROL}")   # control the baseline: the coefficient is copd - healthy
      X <- model.matrix({design}, data = md)
      cf <- "condition{CASE}"
      if (!cf %in% colnames(X)) stop("no coefficient ", cf, " in the design")
      dge <- suppressMessages(calcNormFactors(DGEList(y), method = "TMM"))
      v <- voom(dge, X)
      fit <- eBayes(lmFit(v, X))
      tt <- topTable(fit, coef = cf, number = Inf, sort.by = "none")
      lim <- data.frame(variable = rownames(tt), ave_expr = tt$AveExpr, log_fc = tt$logFC,
                        lfcSE = fit$stdev.unscaled[, cf] * sqrt(fit$s2.post), stat = tt$t, df_total = fit$df.total,
                        p_value = tt$P.Value, adj_p_value = tt$adj.P.Val, stringsAsFactors = FALSE)
    '''
    if COV:  # sensitivity analysis; a cell type whose design with the covariate cannot be fitted is recorded
        try:
            ro.r(fit_r)
        except Exception as e:  # singular design or no residual degrees of freedom
            log(f"  {cell_type}: {design} not fitted ({e})")
            summary.append({**row, "tested": False, "reason": f"{design} not fitted: {e}", "design": design})
            continue
    else:
        ro.r(fit_r)
    with localconverter(ro.default_converter + pandas2ri.converter):
        res_df = pd.DataFrame(ro.r("lim")).copy().reset_index(drop=True)   # a copy that owns its memory
    ro.r("rm(y, md, genes, X, dge, v, fit, tt, lim); invisible(gc(verbose = FALSE))")
    # Hedges' g (published two-group form, lib/gsema_g.py) and its variance for this comparison alone (eq. 5 with gbar = g);
    # step 06 recomputes the variance over a group's comparisons
    ne, nc = int(n[CASE]), int(n[CONTROL])
    res_df["g"] = hedges_g(res_df.stat.to_numpy(), res_df.df_total.to_numpy(), ne, nc)
    res_df["g_var"] = g_variance(res_df.g.to_numpy()[:, None], ne, nc)[:, 0]

    res_df.to_csv(out / f"de_{safe(cell_type)}.tsv", sep="\t", index=False)
    results.append(res_df.assign(cell_type=cell_type, design=design, n_case=ne, n_control=nc))
    summary.append({**row, "tested": True, "reason": "", "design": design, "genes_tested": int(adata_ct.n_vars),
                    "adj_p_below_0.05": int((res_df["adj_p_value"] < 0.05).sum())})


    log(f"  {cell_type}: {design}; {ne} {CASE} vs {nc} {CONTROL}; "
        f"{int((res_df['adj_p_value'] < 0.05).sum())} genes with adjusted p < 0.05")

pd.DataFrame(summary).to_csv(out / "cell_types.tsv", sep="\t", index=False)  # every DE cell type, tested or not
if results:  # all cell types of the comparison together
    pd.concat(results).to_csv(out / "de_all_cell_types.tsv", sep="\t", index=False)
log("done")

# Step 03, one tissue per run: marker genes and differentially expressed genes per Leiden cluster, CellTypist with majority
# voting, and the manual cluster annotation.
# Lung tissues: HLCA marker genes, CellTypist Human_Lung_Atlas, labels named as in the HLCA hierarchy. Blood: CellTypist
# Immune_All_Low and Immune_All_High. Models are frozen with their MD5 (config.CELLTYPIST_MD5).
# Usage: python 03_annotation.py <tissue>           (blood, bal, distal_airway or parenchyma; default blood;
#                                                   ATLAS_RUN=<folder of 02_integration.py>, default 02_integration)
#        python 03_annotation.py <tissue> --apply   (only applies the reviewed manual annotation; no recomputation)
#        python 03_annotation.py <tissue> --stage=<stage>[,...]   (part of the step; stages below, at STAGES)
# Input: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/atlas.h5ad (02_integration.py: scVI neighbours and UMAP, X = log1p
#   of counts normalised by library size, layer "counts")
# Output: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/03_annotation/
#   clusters.tsv.gz, celltypist.tsv.gz   per cell: clusters and UMAP, CellTypist labels (stage outputs)
#   subclusters.tsv.gz            per cell: population and subcluster of stage subcluster (inputs/subclusters_<tissue>.tsv)
#   cells.tsv.gz                  per cell: leiden_1, leiden_2, CellTypist labels and confidence (coarse, fine), UMAP;
#                                 lung tissues: fine = Human_Lung_Atlas (HLCA finest level), coarse = its DE cell type
#   dea_leiden_{1,2}.tsv.gz, dea_leiden_{1,2}_filtered.tsv.gz   Wilcoxon results per cluster
#   markers_leiden_{1,2}_<group>.tsv   marker dotplot values per cluster
#   figures/*.png                 UMAPs, marker dotplots, DE dotplots, dendrograms
#   manual_annotation.tsv         template (cluster, label, reason) to fill in; never overwritten
#   cells_manual_annotation.tsv.gz  written by --apply once the manual annotation has labels
#   unlabelled_by_condition.tsv   written by --apply: cells and unlabelled fraction per condition, overall and per CellTypist
#                                 coarse label

import os  # run folder, model folder and the --apply mode
import sys
from pathlib import Path

from lib.config import (CELLTYPIST_MD5, CELLTYPIST_MODELS, DEV_ROOT, OUT_ROOT, PIPELINE_DIR, REF_DIR, curated_markers,
                    hlca_hierarchy, log)  # models and their MD5 per tissue, HLCA hierarchy

os.environ["CELLTYPIST_FOLDER"] = str(DEV_ROOT / "reference" / "celltypist")  # models stored once, read at import

import celltypist

import matplotlib

matplotlib.use("Agg")  # plots are written to files
import matplotlib.pyplot as plt
import anndata as ad  # make_index_unique for the CellTypist gene names; the plot object below
import scipy.sparse as sp  # markers kept apart
import numpy as np
import pandas as pd
import scanpy as sc
from celltypist import models


# filter out some deprecation and performance warnings that do not affect the code

import warnings

# celltypist switches off all warnings when it is imported, so we restore Python's defaults
warnings.resetwarnings()
for category in (
    DeprecationWarning,
    PendingDeprecationWarning,
    ImportWarning,
    ResourceWarning,
):
    warnings.simplefilter("ignore", category=category)

from numba.core.errors import NumbaDeprecationWarning

warnings.simplefilter("ignore", category=NumbaDeprecationWarning)
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)

sc.set_figure_params(figsize=(5, 5))

TISSUE = next((a for a in sys.argv[1:] if not a.startswith("--")), "blood")  # one tissue per run
if TISSUE not in CELLTYPIST_MODELS:
    sys.exit(f"unknown tissue {TISSUE}; one of {', '.join(CELLTYPIST_MODELS)}")
run = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
out = run / "03_annotation"
fig = out / "figures"
fig.mkdir(parents=True, exist_ok=True)
TEMPLATE = out / "manual_annotation.tsv"  # manual labels come from a file filled in by hand
# --apply reads the reviewed labels of pipeline_py/inputs/manual_annotation_<tissue>.tsv; MANUAL_ANNOTATION overrides it,
# e.g. with a filled-in TEMPLATE
ANNOTATION = Path(os.environ.get("MANUAL_ANNOTATION", PIPELINE_DIR / "inputs" / f"manual_annotation_{TISSUE}.tsv"))
# populations to subcluster (population, resolution, reason); read by stage subcluster
SUBCLUSTERS = PIPELINE_DIR / "inputs" / f"subclusters_{TISSUE}.tsv"


def save(name):
    plt.savefig(fig / name, dpi=150, bbox_inches="tight")
    plt.close("all")


def apply_manual_annotation():
    # The labels come from manual_annotation.tsv (cluster, label, reason), with clusters written as leiden_1:<id> or, to split a
    # resolution-1 cluster, leiden_1:<id>/leiden_2:<id>. A split entry names its resolution-1 parent, labels only the cells in
    # both clusters and takes precedence over the leiden_1 entry of the same cells; a bare leiden_2:<id> entry is not accepted.
    # A subcluster of stage subcluster is written <population>/sub:<id>, the population as in SUBCLUSTERS (leiden_1:<id> or
    # leiden_1:<id>/leiden_2:<id>), and takes precedence over both other entries
    if not ANNOTATION.exists():  # no reviewed labels on the first run
        log(f"{ANNOTATION} does not exist yet; nothing applied")
        return
    cells = pd.read_csv(out / "cells.tsv.gz", sep="\t", dtype={"leiden_1": str, "leiden_2": str}, index_col=0)
    t = pd.read_csv(ANNOTATION, sep="\t", dtype=str, keep_default_na=False)
    t = t[t.label.str.strip() != ""]
    if t.empty:
        log(f"{ANNOTATION} has no labels yet; nothing applied")
        return
    split = t.cluster.str.fullmatch(r"leiden_1:[^/:]+/leiden_2:[^/:]+")
    plain = t.cluster.str.fullmatch(r"leiden_1:[^/:]+")
    subc = t.cluster.str.fullmatch(r"leiden_1:[^/:]+(/leiden_2:[^/:]+)?/sub:[^/:]+")
    bad = sorted(t.cluster[~(split | plain | subc)])
    if bad:
        sys.exit(f"{ANNOTATION}: clusters must be written as leiden_1:<id>, leiden_1:<id>/leiden_2:<id> or "
                 f"<population>/sub:<id>; found {bad}")
    if subc.any():  # subclusters of stage subcluster
        sub = pd.read_csv(out / "subclusters.tsv.gz", sep="\t", index_col=0, dtype=str, keep_default_na=False)
        known = set(sub.population[sub.population != ""])
        unknown = sorted({c.rsplit("/sub:", 1)[0] for c in t.cluster[subc]} - known)
        if unknown:
            sys.exit(f"{ANNOTATION}: populations not subclustered (see {SUBCLUSTERS.name}): {unknown}")
        cells = cells.join(sub)
    cl_annotation = {"leiden_1": dict(zip(t.cluster[plain].str.removeprefix("leiden_1:"), t.label[plain])),
                     "split": dict(zip(t.cluster[split].str.replace("leiden_1:", "").str.replace("leiden_2:", ""), t.label[split]))}
    manual = cells.leiden_1.map(cl_annotation["leiden_1"])
    fine = (cells.leiden_1 + "/" + cells.leiden_2).map(cl_annotation["split"])  # split entries override, within the parent
    manual = fine.where(fine.notna(), manual)
    src = np.where(fine.notna(), "leiden_1:" + cells.leiden_1 + "/leiden_2:" + cells.leiden_2,
                   np.where(manual.notna(), "leiden_1:" + cells.leiden_1, ""))
    if subc.any():  # subcluster entries override, see above
        key = (cells.population + "/sub:" + cells.subcluster).where(cells.population != "")
        finer = key.map(dict(zip(t.cluster[subc], t.label[subc])))
        manual = finer.where(finer.notna(), manual)
        src = np.where(finer.notna(), key, src)
        # a subclustered population's cells not named by a subcluster entry stay unlabelled, whatever their parent entry
        inpop = cells.population != ""
        named = set(c.rsplit("/sub:", 1)[0] for c in t.cluster[subc])
        rest = inpop & cells.population.isin(named) & finer.isna()
        manual[rest] = np.nan
        src = np.where(rest, "", src)
    o = pd.DataFrame({"manual_celltype_annotation": manual, "cluster": src}, index=cells.index)
    o.to_csv(out / "cells_manual_annotation.tsv.gz", sep="\t")
    log(f"manual annotation applied to {manual.notna().sum()} of {len(o)} cells; unlabelled {manual.isna().sum()}")
    # cells left unlabelled per condition, overall and per CellTypist coarse label (lung: its DE cell type), so that labels which
    # leave out more cells of one group are seen before DE
    import h5py
    with h5py.File(run / "atlas.h5ad", "r") as h:
        cond = ad.io.read_elem(h["obs"])["condition"].astype(str).reindex(o.index)
    u = pd.DataFrame({"group": cells.celltypist_cell_label_coarse.astype(str), "condition": cond, "unlabelled": manual.isna()})
    summ = pd.concat([u.assign(group="all cells"), u]).pivot_table(index="group", columns="condition", values="unlabelled",
                                                                    aggfunc=["size", "mean"])
    summ.columns = [f"{'cells' if f == 'size' else 'unlabelled_fraction'}_{c}" for f, c in summ.columns]
    summ.to_csv(out / "unlabelled_by_condition.tsv", sep="\t", float_format="%.4f")
    log("unlabelled by condition (all cells): " + ", ".join(f"{c} {v:.1%}" for c, v in u.groupby("condition").unlabelled.mean().items()))
    a = sc.AnnData(obs=o.assign(manual_celltype_annotation=o.manual_celltype_annotation.astype("category")))
    a.obsm["X_umap"] = cells[["umap_1", "umap_2"]].to_numpy()
    sc.pl.umap(a, color=["manual_celltype_annotation"], show=False)
    save("umap_manual_celltype_annotation.png")


if "--apply" in sys.argv:  # apply the filled-in manual annotation without recomputing anything
    apply_manual_annotation()
    sys.exit(0)

# --stage=<stage>[,<stage>...] runs part of the step, so that a large tissue can run in several parts; without it every stage
# runs in order. Stages: cluster (Leiden, UMAPs, marker dotplots; writes clusters.tsv.gz), de_leiden_1 and de_leiden_2 (one
# resolution each; read clusters.tsv.gz), celltypist (writes celltypist.tsv.gz), subcluster (Leiden on the step 02 neighbour
# graph restricted to each population of SUBCLUSTERS; writes subclusters.tsv.gz; reads the graph only), assemble (the
# cell-level table and the manual annotation; reads the tables, not the atlas)
STAGES = ["cluster", "de_leiden_1", "de_leiden_2", "celltypist", "subcluster", "assemble"]
_st = [x.split("=", 1)[1].split(",") for x in sys.argv[1:] if x.startswith("--stage=")]
RUN = _st[0] if _st else STAGES
if set(RUN) - set(STAGES):
    sys.exit(f"unknown stage {sorted(set(RUN) - set(STAGES))}; stages: {', '.join(STAGES)}")


def subcluster():
    # A resolution-1 or resolution-2 cluster that mixes cell types is clustered again with Leiden on the step 02 neighbour graph
    # restricted to its cells (scanpy's restrict_to), with the population's own resolution; the subcluster ids are those of
    # scanpy (the population name before the comma dropped)
    if not SUBCLUSTERS.exists():
        log(f"{SUBCLUSTERS} does not exist; no subclusters")
        return
    import h5py
    pops = pd.read_csv(SUBCLUSTERS, sep="\t", dtype=str)
    cl = pd.read_csv(out / "clusters.tsv.gz", sep="\t", index_col=0, dtype={"leiden_1": str, "leiden_2": str})
    with h5py.File(run / "atlas.h5ad", "r") as h:
        g = ad.io.read_elem(h["obsp"]["connectivities"])
    a = sc.AnnData(obs=cl[["leiden_1", "leiden_2"]].copy(), obsp={"connectivities": g})
    res = pd.DataFrame({"population": "", "subcluster": ""}, index=cl.index)
    for _, r in pops.iterrows():
        m = r.population.split("/")
        mask = cl.leiden_1 == m[0].removeprefix("leiden_1:")
        if len(m) > 1:
            mask &= cl.leiden_2 == m[1].removeprefix("leiden_2:")
        if (res.population[mask] != "").any():
            sys.exit(f"{SUBCLUSTERS}: populations overlap at {r.population}")
        a.obs["target"] = pd.Categorical(np.where(mask, "target", "other"))
        sc.tl.leiden(a, resolution=float(r.resolution), restrict_to=("target", ["target"]), key_added="sub",
                     flavor="igraph", n_iterations=2, obsp="connectivities")
        res.loc[mask, "population"] = r.population
        res.loc[mask, "subcluster"] = a.obs.loc[mask, "sub"].astype(str).str.split(",").str[-1].values
        log(f"{r.population}: {int(mask.sum())} cells, {res.subcluster[mask].nunique()} subclusters at resolution {r.resolution}")
    res.to_csv(out / "subclusters.tsv.gz", sep="\t")


def assemble():
    # the cell-level annotation is written as a table, with the UMAP for plotting, joined from the tables of stages cluster and
    # celltypist
    cl = pd.read_csv(out / "clusters.tsv.gz", sep="\t", index_col=0, dtype={"leiden_1": str, "leiden_2": str})
    ct = pd.read_csv(out / "celltypist.tsv.gz", sep="\t", index_col=0)
    if not ct.index.equals(cl.index):
        sys.exit("celltypist.tsv.gz and clusters.tsv.gz: cells differ")
    cells = cl[["leiden_1", "leiden_2"]].join(ct).join(cl[["umap_1", "umap_2"]])
    cells.to_csv(out / "cells.tsv.gz", sep="\t")

    if not TEMPLATE.exists():  # template for the manual labels; never overwritten
        pd.DataFrame({"cluster": [f"leiden_1:{c}" for c in sorted(cells.leiden_1.unique(), key=int)],
                      "label": "", "reason": ""}).to_csv(TEMPLATE, sep="\t", index=False)
        log(f"template for manual annotation written: {TEMPLATE}")
    apply_manual_annotation()


if set(RUN) <= {"subcluster", "assemble"}:  # no atlas needed
    if "subcluster" in RUN:
        subcluster()
    if "assemble" in RUN:
        assemble()
    log("done")
    sys.exit(0)

adata = sc.read_h5ad(run / "atlas.h5ad")
adata.layers.pop("logcounts", None)
log(f"atlas: {adata.n_obs} cells, {adata.n_vars} genes")

# curated markers: blood, the CellTypist Pan Immune Atlas v2 markers of the Immune_All_Low cell types, grouped below by their
# Immune_All_High cell type; lung tissues, the HLCA marker genes (Supplementary Table 6), grouped by HLCA compartment
# (ann_level_1)
markers_table, marker_genes = curated_markers(TISSUE)
if TISSUE == "blood":
    high_of_low = dict(zip(markers_table["Low-hierarchy cell types"], markers_table["High-hierarchy cell types"]))
else:
    hier = hlca_hierarchy()
    high_of_low = {ct: hier.ann_level_1[ct] for ct in marker_genes}

# curated markers not measured by every cohort (written by 02_integration.py); their values come only from cells of the
# cohorts that measured them, and their labels say how many cohorts did
mx = sc.read_h5ad(run / "markers_unshared.h5ad")
if not mx.obs_names.equals(adata.obs_names):
    sys.exit("markers_unshared.h5ad: cells differ from the atlas")
n_ds = len(mx.uns["datasets"])
mx_label = {g: f"{g} ({int(n)}/{n_ds})" for g, n in mx.var.n_datasets.items()}
mx_cells = {g: adata.obs["dataset"].isin([d for d in mx.uns["datasets"] if mx.var.loc[g, f"measured_{d}"]]).values for g in mx.var_names}
log(f"markers outside the shared genes: {', '.join(mx_label.values())}")


_shared_m = sorted({m for v in marker_genes.values() for m in v} & set(adata.var_names))
_mcols = {"atlas": (sp.csc_matrix(adata[:, _shared_m].X), {g: i for i, g in enumerate(_shared_m)}),  # one slice of all markers
          "apart": (sp.csc_matrix(mx.X), {g: i for i, g in enumerate(mx.var_names)})}


def dot_tables(res, genes):  # mean (of X, log1p normalised) and fraction expressing per cluster, as sc.pl.dotplot
    """computes them, for a shared gene over all cells and for a marker kept apart over the cells that measured it."""
    groups = adata.obs[res].cat.categories
    color, size = pd.DataFrame(index=groups, dtype=float), pd.DataFrame(index=groups, dtype=float)
    for g in genes:
        src, keep, lab = ("atlas", np.ones(adata.n_obs, bool), g) if g in adata.var_names else ("apart", mx_cells[g], mx_label[g])
        M, col = _mcols[src]
        v = M[:, col[g]].toarray().ravel()[keep]
        c = adata.obs[res].values[keep]
        d = pd.DataFrame({"v": v, "c": c})
        color[lab] = d.groupby("c", observed=False).v.mean().reindex(groups)
        size[lab] = d.assign(e=d.v > 0).groupby("c", observed=False).e.mean().reindex(groups)
    return color, size


marker_genes_in_data = {}
for ct, markers in marker_genes.items():
    markers_found = []
    for marker in markers:
        if marker in adata.var.index or marker in mx.var_names:  # or measured by some cohorts (kept apart)
            markers_found.append(marker)
    marker_genes_in_data[ct] = markers_found
st = pd.read_csv(run / "curated_markers_status.tsv", sep="\t", index_col=0).status  # written by 02_integration.py
for k in ["excluded_step_01", "under_20_cells", "not_measured"]:
    log(f"curated markers not used, {k.replace('_', ' ')}: " + ", ".join(st.index[st == k]))


# every Immune_All_High cell type (lung tissues: HLCA compartment) is a group, and each group's cell types are plotted
# together below
groups = {}
for ct, hi in high_of_low.items():
    groups.setdefault(hi, []).append(ct)


if "cluster" in RUN:  # stage cluster, see STAGES
    sc.tl.leiden(adata, resolution=1, key_added="leiden_1", flavor="igraph", n_iterations=2)
    sc.pl.umap(adata, color="leiden_1", show=False)
    save("umap_leiden_1.png")
    sc.tl.leiden(adata, resolution=2, key_added="leiden_2", flavor="igraph", n_iterations=2)
    sc.pl.umap(adata, color="leiden_2", legend_loc="on data", show=False)
    save("umap_leiden_2.png")
    sc.pl.umap(adata, color="leiden_1", legend_loc="on data", show=False)
    save("umap_leiden_1_on_data.png")
    log(f"Leiden: {adata.obs.leiden_1.nunique()} clusters at resolution 1, {adata.obs.leiden_2.nunique()} at resolution 2")

    for res in ["leiden_1", "leiden_2"]:  # dotplots per cluster at both resolutions
        for hi, cts in groups.items():  # one dotplot per Immune_All_High cell type (lung: HLCA compartment)
            group_markers = {
                ct: [m for m in ct_markers if m in adata.var.index or m in mx.var_names]  # or kept apart
                for ct, ct_markers in marker_genes.items()
                if ct in cts
            }
            group_markers = {ct: m for ct, m in group_markers.items() if m}  # drop cell types without markers in the data
            if not group_markers:
                continue
            # the dotplot is drawn from the tables of dot_tables, so that a marker kept apart uses only the cells that measured it; each
            # gene is scaled to 0-1 across clusters, as scanpy's standard_scale="var"
            genes = list(dict.fromkeys(m for ms in group_markers.values() for m in ms))
            color, size = dot_tables(res, genes)
            color = (color - color.min()) / (color.max() - color.min()).replace(0, 1)
            labelled = {ct: [m if m in adata.var_names else mx_label[m] for m in ms] for ct, ms in group_markers.items()}
            plot = ad.AnnData(X=sp.csr_matrix((adata.n_obs, len(color.columns))), obs=adata.obs[[res]],
                              var=pd.DataFrame(index=color.columns))  # carries only the clusters and gene labels for the plot
            cols = [m for ms in labelled.values() for m in ms]  # a marker of several cell types is drawn once per cell type, as
            sc.pl.DotPlot(plot, var_names=labelled, groupby=res, dot_color_df=color[cols], dot_size_df=size[cols]).make_figure()  # sc.pl.dotplot does
            save(f"dotplot_markers_{res}_{hi.replace(' ', '_').replace('/', '_')}.png")
            tab = pd.concat({"mean_scaled": color, "fraction": size}, axis=1).stack(level=1, future_stack=True)
            tab.rename_axis(["cluster", "gene"]).to_csv(out / f"markers_{res}_{hi.replace(' ', '_').replace('/', '_')}.tsv", sep="\t")
    adata.obs[["leiden_1", "leiden_2"]].assign(umap_1=adata.obsm["X_umap"][:, 0], umap_2=adata.obsm["X_umap"][:, 1]).to_csv(
        out / "clusters.tsv.gz", sep="\t")  # read by the later stages
else:  # the clusters of stage cluster
    _cl = pd.read_csv(out / "clusters.tsv.gz", sep="\t", index_col=0, dtype={"leiden_1": str, "leiden_2": str})
    if not _cl.index.equals(adata.obs_names):
        sys.exit("clusters.tsv.gz: cells differ from the atlas")
    for res in ["leiden_1", "leiden_2"]:
        adata.obs[res] = pd.Categorical(_cl[res], categories=sorted(_cl[res].unique(), key=int))

# --- cells 54, 57 and 58 (manual cluster -> label dictionary): replaced by manual_annotation.tsv, see apply_manual_annotation ---

# X stored as CSC instead of CSR (same values): the Wilcoxon test takes a few genes at a time over all cells, a column slice
# that scans the whole CSR matrix each time; nothing after the differential expression reads X (CellTypist uses the counts
# layer, the dendrograms X_pca)
if any(f"de_{r}" in RUN for r in ("leiden_1", "leiden_2")):  # DE stages only, see STAGES
    adata.X = sp.csc_matrix(adata.X)

for res in [r for r in ["leiden_1", "leiden_2"] if f"de_{r}" in RUN]:  # one stage per resolution
    sc.tl.rank_genes_groups(
        adata, groupby=res, method="wilcoxon", key_added=f"dea_{res}"
    )
    sc.tl.dendrogram(
        adata,
        groupby=res,
    )

    sc.pl.rank_genes_groups_dotplot(
        adata, groupby=res, standard_scale="var", n_genes=5, key=f"dea_{res}", show=False
    )
    save(f"dotplot_dea_{res}.png")
    sc.tl.filter_rank_genes_groups(
        adata,
        min_in_group_fraction=0.2,
        max_out_group_fraction=0.2,
        key=f"dea_{res}",
        key_added=f"dea_{res}_filtered",
    )
    sc.pl.rank_genes_groups_dotplot(
        adata,
        groupby=res,
        standard_scale="var",
        n_genes=5,
        key=f"dea_{res}_filtered",
        show=False,
    )
    save(f"dotplot_dea_{res}_filtered.png")
    for key in (f"dea_{res}", f"dea_{res}_filtered"):
        sc.get.rank_genes_groups_df(adata, group=None, key=key).to_csv(out / f"{key}.tsv.gz", sep="\t", index=False)
    log(f"{res}: differential expression done")


if "celltypist" in RUN:  # stage celltypist, see STAGES
    adata_celltypist = sc.AnnData(  # counts, cell metadata and the neighbourhood graph only:
        X=adata.layers["counts"].copy(),  # a full copy of the atlas would double its memory. With the graph,
        obs=adata.obs[[]].copy(),  # CellTypist's majority voting over-clusters on it (here the scVI
        var=adata.var[[]].copy(),  # neighbours) instead of building a new one
        obsp={"connectivities": adata.obsp["connectivities"], "distances": adata.obsp["distances"]},
        uns={"neighbors": adata.uns["neighbors"]},
    )  # set adata.X to raw counts
    sc.pp.normalize_total(
        adata_celltypist, target_sum=10**4
    )  # normalize to 10,000 counts per cell
    sc.pp.log1p(adata_celltypist)  # log-transform
    # X is kept sparse: CellTypist accepts sparse input

    # the models are read from CELLTYPIST_FOLDER, where they are downloaded once: Immune_All_Low and Immune_All_High (v2) for
    # blood, Human_Lung_Atlas (v2) for the lung tissues
    missing = [m for m in CELLTYPIST_MODELS[TISSUE] if not (Path(os.environ["CELLTYPIST_FOLDER"]) / "data" / "models" / m).exists()]
    if missing:
        sys.exit(f"CellTypist models missing in {os.environ['CELLTYPIST_FOLDER']}: {missing}; download them first")
    import hashlib  # the models are the frozen files (MD5 in config.CELLTYPIST_MD5)
    for m in CELLTYPIST_MODELS[TISSUE]:
        f, md5 = Path(os.environ["CELLTYPIST_FOLDER"]) / "data" / "models" / m, CELLTYPIST_MD5[m]
        if hashlib.md5(f.read_bytes()).hexdigest() != md5:
            sys.exit(f"{f}: MD5 differs from the frozen model ({md5})")

    # lung tissues: one model, Human_Lung_Atlas, whose 61 labels are the HLCA finest level; its coarse label is the DE cell type
    # of the majority-voting label (HLCA level 4, else 3, else 2) instead of a second model
    model_low = models.Model.load(model=CELLTYPIST_MODELS[TISSUE][0])
    model_high = models.Model.load(model="Immune_All_High.pkl") if TISSUE == "blood" else None


    def map_model_genes(model):  # the models name genes by older symbols; mapped with the rule of the data
        """Rename the model's genes to the atlas gene names: symbol -> its GRCh38-2020-A Ensembl ID -> the reference gene with
        that ID; otherwise the reference gene whose symbol is the same and unique, if no other model gene reached it."""
        gtf = pd.read_csv(REF_DIR / "genes" / "genes.gtf.gz", sep="\t", comment="#", header=None, usecols=[2, 8], dtype=str)
        gtf = gtf[gtf[2] == "gene"][8]
        ref = pd.DataFrame({"gene_id": gtf.str.extract(r'gene_id "([^"]+)"')[0].values,
                            "gene_name": gtf.str.extract(r'gene_name "([^"]+)"')[0].values})
        atlas_name = pd.Series(ad.utils.make_index_unique(pd.Index(ref.gene_name)).values, index=ref.gene_id.values)  # as step 01
        f20 = pd.read_csv(PIPELINE_DIR / "reference" / "GRCh38-2020-A_features.tsv.gz", sep="\t", header=None, dtype=str)
        s20 = f20[f20[1].map(f20[1].value_counts()) == 1].set_index(1)[0]
        s24 = ref[ref.gene_name.map(ref.gene_name.value_counts()) == 1].set_index("gene_name").gene_id
        feat = pd.Series(model.features)
        t = feat.map(s20).where(lambda x: x.isin(atlas_name.index))
        sym = feat.map(s24)
        cand = t.isna() & sym.notna() & ~sym.isin(t.dropna()) & ~sym.duplicated(keep=False)
        t[cand] = sym[cand]
        new = np.where(t.notna(), atlas_name.reindex(t.fillna("")).values, "unmapped:" + feat.values)  # unmapped: matches no gene
        model.classifier.features = new
        log(f"CellTypist genes mapped: {int(t.notna().sum() - cand.sum())} by 2020-A ID, {int(cand.sum())} by symbol, "
            f"{int(t.isna().sum())} unmapped, of {len(feat)}")
        return model


    model_low = map_model_genes(model_low)
    if model_high is not None:  # blood only
        model_high = map_model_genes(model_high)

        log("Immune_All_High cell types:", len(model_high.cell_types))
    log(f"{CELLTYPIST_MODELS[TISSUE][0]} cell types:", len(model_low.cell_types))

    if model_high is not None:  # blood only
        predictions_high = celltypist.annotate(
            adata_celltypist, model=model_high, majority_voting=True
        )

        predictions_high_adata = predictions_high.to_adata()

        adata.obs["celltypist_cell_label_coarse"] = predictions_high_adata.obs.loc[
            adata.obs.index, "majority_voting"
        ]
        adata.obs["celltypist_conf_score_coarse"] = predictions_high_adata.obs.loc[
            adata.obs.index, "conf_score"
        ]
        del predictions_high, predictions_high_adata

    predictions_low = celltypist.annotate(
        adata_celltypist, model=model_low, majority_voting=True
    )
    predictions_low_adata = predictions_low.to_adata()
    adata.obs["celltypist_cell_label_fine"] = predictions_low_adata.obs.loc[
        adata.obs.index, "majority_voting"
    ]
    adata.obs["celltypist_conf_score_fine"] = predictions_low_adata.obs.loc[
        adata.obs.index, "conf_score"
    ]
    del predictions_low, predictions_low_adata, adata_celltypist
    if model_high is None:  # lung tissues, coarse = DE cell type of the fine label
        adata.obs["celltypist_cell_label_coarse"] = adata.obs.celltypist_cell_label_fine.astype(str).map(hier.de_cell_type).astype("category")
        adata.obs["celltypist_conf_score_coarse"] = adata.obs.celltypist_conf_score_fine
    log("CellTypist done")

    sc.pl.umap(
        adata,
        color=["celltypist_cell_label_coarse", "celltypist_conf_score_coarse"],
        frameon=False,
        sort_order=False,
        wspace=1,
        show=False,
    )
    save("umap_celltypist_coarse.png")

    sc.pl.umap(
        adata,
        color=["celltypist_cell_label_fine", "celltypist_conf_score_fine"],
        frameon=False,
        sort_order=False,
        wspace=1,
        show=False,
    )
    save("umap_celltypist_fine.png")

    sc.tl.dendrogram(
        adata,
        groupby="celltypist_cell_label_fine",
    )

    sc.pl.dendrogram(adata, groupby="celltypist_cell_label_fine", show=False)
    save("dendrogram_celltypist_fine.png")
    adata.obs[["celltypist_cell_label_coarse", "celltypist_conf_score_coarse", "celltypist_cell_label_fine",
               "celltypist_conf_score_fine"]].to_csv(out / "celltypist.tsv.gz", sep="\t")  # read by stage assemble

if "subcluster" in RUN:  # stage subcluster, see STAGES
    subcluster()
if "assemble" in RUN:  # stage assemble, see STAGES
    assemble()
log("done")

# Step 02, one tissue per run (parenchyma, blood, distal_airway, bal): donor sex -> merge of the tissue's samples -> gene
# filter on the merged object (min_cells 20) -> normalisation -> highly variable genes and scVI with the 10x library as
# batch, neighbours -> Leiden. Highly variable genes and scVI use the genes shared by every cohort of the tissue.
# Usage: python 02_integration.py <tissue>   (ATLAS_DATASETS=a,b,c and ATLAS_RUN=<folder> for a subset run)
#        python 02_integration.py <tissue> --donors   (re-reads each cohort's donors.tsv of step 00 into an existing run:
#        condition, in_contrast and the sex call from the stored scores; atlas obs, donor_sex.tsv and
#        confounding.tsv rewritten; nothing else recomputed)
# Output: $PIPELINE_OUT/py/tissues/<tissue>/02_integration/: atlas.h5ad (all kept genes; X log1p-normalised, layer counts; obsm X_pca,
#   X_umap_unintegrated, X_scVI, X_umap; leiden clusterings), scvi_model/, donor_sex.tsv, confounding.tsv,
#   genes.tsv, markers_unshared.h5ad (curated markers not measured by every cohort, for step 03),
#   curated_markers_status.tsv (whether each curated marker is in the atlas, kept apart, excluded, under 20 cells or not measured)
#   cells_no_shared_counts.tsv (cells removed for having no counts in the shared genes, with cohort, library and donor)

import warnings

# This looks for any warning containing this specific text
warnings.filterwarnings("ignore", message=".*encoding metadata.*")
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.simplefilter(action="ignore", category=FutureWarning)
warnings.filterwarnings(
    "ignore", message=".*The default of observed=False is deprecated.*"
)

import anndata as ad  # needed to read and merge the per-sample files of step 01
import numpy as np
import pandas as pd
import scanpy as sc
import scvi

import scipy.sparse as sp  # markers kept apart
from lib.config import DATASETS, DEV_ROOT, INPUT_ROOT, OUT_ROOT, SEX_RECORD, SEX_Y_GENES, curated_markers, dataset_dir, log
import sys  # the tissue on the command line
TISSUE = sys.argv[1]
if TISSUE not in set(DATASETS.tissue):
    raise SystemExit(f"tissue {TISSUE} is not in pipeline_py/datasets.tsv ({', '.join(sorted(set(DATASETS.tissue)))})")


scvi.settings.seed = 0  # for reproducibility
import os  # optional subset and output folder
RUN_DATASETS = [d for d in os.environ.get("ATLAS_DATASETS", ",".join(DATASETS.dataset[DATASETS.tissue == TISSUE])).split(",") if d]
out = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
out.mkdir(parents=True, exist_ok=True)

# ===== donor sex and the merge of the samples =====
# Reference genes of GRCh38-2024-A with chromosome and position (written by step 00 from the Cell Ranger GTF)
genes = pd.read_csv(DEV_ROOT / "reference" / "genes.tsv", sep="\t")
# the Staedtler et al. 2013 panel (RPS4Y1, EIF1AY, DDX3Y, KDM5D) against XIST, by gene ID
y_ids = set(genes.gene_id[genes.gene_name.isin(SEX_Y_GENES)])
xist_id = genes.gene_id[genes.gene_name == "XIST"].iloc[0]

def donor_table(ds):  # step 00's donors, one row per donor (condition and in_contrast are donor-level)
    donors = pd.read_csv(INPUT_ROOT / ds / "donors.tsv", sep="\t", dtype=str)
    if donors.groupby("donor_id")[["condition", "in_contrast"]].nunique().gt(1).any().any():
        raise SystemExit(f"{ds}: a donor with two conditions or contrast flags in donors.tsv")
    return donors.drop_duplicates("donor_id").set_index("donor_id")


def sex_call(per, rec):  # the sex used per donor from its prediction and its record
    per["sex_recorded"] = (per.donor_id.map(rec.sex_reported).fillna("").astype(str).str.strip().str.lower().map(SEX_RECORD)
                           if "sex_reported" in rec else np.nan)
    per["sex_recorded"] = per.sex_recorded.fillna("")
    amb = per.sex_predicted == "ambiguous"
    per["inferred_sex"] = np.where(amb, per.sex_recorded.replace("", "unknown"), per.sex_predicted)  # the sex used
    per["sex_basis"] = np.select(  # every replacement listed per donor
        [amb & (per.sex_recorded != ""), amb, per.sex_recorded == "", per.sex_recorded != per.sex_predicted],
        ["record (prediction ambiguous)", "unknown (no record, prediction ambiguous)", "prediction (no record)",
         "prediction (record contradicted)"], default="record and prediction agree")
    return per


if "--donors" in sys.argv:  # see Usage; for donor metadata corrected after integration
    import h5py
    sex = pd.read_csv(out / "donor_sex.tsv", sep="\t", dtype={"donor_id": str})
    with h5py.File(out / "atlas.h5ad", "r") as h:
        obs = ad.io.read_elem(h["obs"])
    rows = []
    for ds, per in sex.groupby("dataset", sort=False):
        rec = donor_table(ds)
        per = sex_call(per.drop(columns=["sex_recorded", "inferred_sex", "sex_basis"]).copy(), rec)
        per["condition"] = per.donor_id.map(rec.condition)
        rows.append(per)
        m = (obs.dataset == ds).values
        dn = obs.donor_id[m].astype(str)
        new = {"condition": dn.map(rec.condition).values, "in_contrast": (dn.map(rec.in_contrast) == "True").values,
               "inferred_sex": dn.map(per.set_index("donor_id").inferred_sex).values}
        for c, v in new.items():
            changed = int((obs.loc[m, c].astype(str).values != pd.Series(v).astype(str).values).sum())
            if changed:
                log(f"{ds}: {c} changed in {changed} cells")
            obs[c] = obs[c].astype(object)
            obs.loc[m, c] = v
    obs["in_contrast"] = obs.in_contrast.astype(bool)
    for c in ("condition", "inferred_sex"):
        obs[c] = obs[c].astype("category")
    with h5py.File(out / "atlas.h5ad", "r+") as h:
        del h["obs"]
        ad.io.write_elem(h, "obs", obs)
    sex = pd.concat(rows)[sex.columns]
    sex.round(2).to_csv(out / "donor_sex.tsv", sep="\t", index=False)
    sex.groupby(["dataset", "condition", "inferred_sex"]).size().unstack(fill_value=0).reset_index().to_csv(
        out / "confounding.tsv", sep="\t", index=False)
    log("donor columns refreshed")
    sys.exit(0)

parts, sex_rows = [], []
for ds in RUN_DATASETS:
    d = dataset_dir(ds, "01_quality_control") / "samples"
    if not d.exists() or not any(d.glob("*.h5ad")):
        log(f"{ds}: no step-01 output, skipped")
        continue
    # only the samples of the cohort's step 00 inputs, so that a file left by another run never enters the integration
    cur = set(pd.read_csv(INPUT_ROOT / ds / "donors.tsv", sep="\t", dtype=str).sample_id)
    fs = sorted(f for f in d.glob("*.h5ad") if f.stem in cur)
    if len(fs) != len(cur):
        raise SystemExit(f"{ds}: step 01 samples missing for {sorted(cur - {f.stem for f in fs})}")
    a = ad.concat([ad.read_h5ad(f) for f in fs], merge="same")
    a.obs["dataset"] = ds
    a.obs_names = ds + ":" + a.obs_names
    lib = a.obs["library"].astype(str)
    if a.obs["library"].isna().any() or lib.isin(["", "nan", "None"]).any():  # the integration batch
        raise SystemExit(f"{ds}: {int((a.obs['library'].isna() | lib.isin(['', 'nan', 'None'])).sum())} cells without a library ID")
    a.obs["library"] = ds + ":" + lib  # unique across datasets
    rec = donor_table(ds)  # per donor, not per sample: a pooled sample holds donors of both conditions (Jimenez2026)
    a.obs["condition"] = a.obs.donor_id.map(rec.condition).values
    a.obs["in_contrast"] = (a.obs.donor_id.map(rec.in_contrast).astype(str) == "True").values  # contrast exclusions flagged
    a.obs["disease"] = "COPD"
    a.obs["tissue_group"] = TISSUE
    # per donor one pseudobulk over all its cells, of the counts before ambient correction; score
    # log2((CPM of the four Y genes + 1) / (CPM of XIST + 1)): male > 1, female < -1, ambiguous between. The prediction is used
    # where no sex is recorded and replaces a record it contradicts; a record is kept when the prediction is ambiguous
    gid = a.var.gene_ids.values
    X = (a.layers["counts"] if "counts" in a.layers else a.X).tocsr()  # counts before ambient correction
    # (layer "counts" of step 01 where DecontX ran; X where the authors corrected the counts)
    tot = np.asarray(X.sum(1)).ravel()
    xs = np.asarray(X[:, gid == xist_id].sum(1)).ravel()
    ys = np.asarray(X[:, np.isin(gid, list(y_ids))].sum(1)).ravel()
    per = pd.DataFrame({"donor_id": a.obs.donor_id.values, "condition": a.obs.condition.values, "total": tot, "xist": xs, "y": ys})
    per = per.groupby(["donor_id", "condition"], observed=True)[["total", "xist", "y"]].sum().reset_index()
    per["XIST_CPM"] = 1e6 * per.xist / per.total
    per["chrY_CPM"] = 1e6 * per.y / per.total
    per["sex_score"] = np.log2((per.chrY_CPM + 1) / (per.XIST_CPM + 1))
    per["sex_predicted"] = np.select([per.sex_score > 1, per.sex_score < -1], ["M", "F"], default="ambiguous")
    per = sex_call(per, rec)  # the recorded sex against the prediction
    per.insert(0, "dataset", ds)
    sex_rows.append(per)
    a.obs["inferred_sex"] = a.obs.donor_id.map(per.set_index("donor_id").inferred_sex).values
    # X of step 01 holds the corrected counts (DecontX, or the authors' correction), the counts of every later step; a file
    # with a decontX_counts layer holds them there
    if "decontX_counts" in a.layers:
        a.X = a.layers.pop("decontX_counts")
    a.layers.pop("counts", None)  # the uncorrected counts serve the sex step only; the merged layer "counts" is set from X below
    parts.append(a)
    log(f"{ds}: {a.n_obs} cells, {per.shape[0]} donors ({(per.inferred_sex == 'F').sum()} female); sex basis: "
        + "; ".join(f"{k} {v}" for k, v in per.sex_basis.value_counts().items()))

sex = pd.concat(sex_rows)
sex.round(2).to_csv(out / "donor_sex.tsv", sep="\t", index=False)
conf = sex.groupby(["dataset", "condition", "inferred_sex"]).size().unstack(fill_value=0).reset_index()
conf.to_csv(out / "confounding.tsv", sep="\t", index=False)  # confounding check (donor sex)
# the merged object keeps the genes shared by all cohorts (inner join below). Curated markers that some cohort did not
# measure are kept apart for annotation (step 03), with a record of which cohort measured each; unmeasured is not zero
shared = set.intersection(*[set(a.var_names) for a in parts])
measured_any = set.union(*[set(a.var_names) for a in parts])
extra = sorted({m for v in curated_markers(TISSUE)[1].values() for m in v} & (measured_any - shared))  # the tissue's markers
xparts = []
for a in parts:
    have = [g for g in extra if g in a.var_names]
    idx = {g: i for i, g in enumerate(have)}
    sub = a[:, have].X.tocsc() if have else sp.csc_matrix((a.n_obs, 0))
    cols = [sub[:, idx[g]] if g in idx else sp.csc_matrix((a.n_obs, 1)) for g in extra]
    x = ad.AnnData(X=sp.hstack(cols).tocsr() if extra else sp.csr_matrix((a.n_obs, 0)),
                   obs=pd.DataFrame({"dataset": a.obs["dataset"].values}, index=a.obs_names),
                   var=pd.DataFrame({f"measured_{a.obs['dataset'].iloc[0]}": [g in idx for g in extra]}, index=extra))
    xparts.append(x)
markers_extra = ad.concat(xparts, merge="first")  # one var column per dataset: measured or not
del xparts
log(f"genes: {len(shared)} shared by all datasets, {len(measured_any)} measured by any; curated markers outside the shared "
    f"genes, kept for annotation: {len(extra)} ({', '.join(extra)})")
adata_raw = ad.concat(parts, merge="same")  # one AnnData with all samples; inner join = shared genes
if not adata_raw.obs_names.equals(markers_extra.obs_names):  # the two objects must hold the same cells in the same order
    raise SystemExit("marker genes outside the shared set: cell order differs from the atlas")
del parts
# cells with no counts in the genes shared by every cohort of the tissue are removed here, the first point where that gene
# set is known: their corrected counts (step 01) lie only in genes some cohort did not measure, so they would have no size
# factor. Listed one per cell in cells_no_shared_counts.tsv (cohort, library, donor)
none = np.asarray(adata_raw.X.sum(axis=1)).ravel() == 0
adata_raw.obs.loc[none, ["dataset", "library", "donor_id"]].rename_axis("cell_id").to_csv(
    out / "cells_no_shared_counts.tsv", sep="\t")
log("cells with no counts in the shared genes, removed: " + (", ".join(
    f"{k} {v}" for k, v in adata_raw.obs.dataset[none].value_counts().items() if v) if none.any() else "none"))
if none.any():
    adata_raw = adata_raw[~none].copy()
    markers_extra = markers_extra[~none].copy()
adata_raw.layers["counts"] = adata_raw.X.copy()  # the corrected counts
# ===== normalisation, integration and clustering =====

batch_key = "library"  # the 10x library (capture) as batch
adata = adata_raw
del adata_raw
sc.pp.filter_genes(adata, min_cells=20)
# safeguard: a cell with no counts in the atlas genes has no size factor. Step 01 removes cells emptied by ambient
# correction or by the gene removal, and the block above those with no counts in the shared genes, so such a cell would
# have counts only in shared genes detected in fewer than 20 cells; the run stops
empty = np.asarray(adata.X.sum(axis=1)).ravel() == 0
if empty.any():
    raise SystemExit("cells with no counts in the atlas genes (no size factor), run stopped: " + ", ".join(
        f"{k} {v}" for k, v in adata.obs.dataset[empty].value_counts().items() if v))
# the same gene filter for the markers kept apart; a cohort that did not measure a gene has no entries for it, so only
# cells of the cohorts that measured it are counted
extra_n = pd.Series(np.asarray((markers_extra.X > 0).sum(axis=0)).ravel(), index=markers_extra.var_names)
markers_extra = markers_extra[:, (extra_n >= 20).values].copy()
# why each curated marker is or is not available for annotation (step 03 reads this table)
cur = sorted({m for v in curated_markers(TISSUE)[1].values() for m in v})  # the tissue's markers
excl = set().union(*[set(pd.read_csv(dataset_dir(ds, "01_quality_control") / "excluded_genes.tsv", sep="\t").gene_name)
                     for ds in RUN_DATASETS])  # excluded by step 01
status = pd.Series(
    ["in_atlas" if m in adata.var_names else
     "kept_apart" if m in markers_extra.var_names else
     "excluded_step_01" if m in excl else
     "under_20_cells" if m in measured_any else "not_measured" for m in cur], index=cur, name="status")
status.rename_axis("gene").to_csv(out / "curated_markers_status.tsv", sep="\t")
log("curated markers: " + "; ".join(f"{k} {v}" for k, v in status.value_counts().items()) +
    "; under 20 cells: " + ", ".join(status.index[status == "under_20_cells"]) +
    "; excluded by step 01: " + ", ".join(status.index[status == "excluded_step_01"]) +
    "; not measured: " + ", ".join(status.index[status == "not_measured"]))
adata.var.to_csv(out / "genes.tsv", sep="\t")  # record of the genes kept
adata.X = adata.layers["counts"].copy()
lib_size = np.asarray(adata.X.sum(axis=1)).ravel()  # each cell's counts over the atlas genes, for the markers kept apart
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
# the markers kept apart are normalised with each cell's atlas size factor (normalize_total's default target, the median
# library size), so their values are on the scale of the atlas genes; then log1p
scale = np.median(lib_size[lib_size > 0]) / lib_size
markers_extra.layers["counts"] = markers_extra.X.copy()
markers_extra.X = sp.csr_matrix(markers_extra.X.multiply(scale[:, None]))
markers_extra.X.data = np.log1p(markers_extra.X.data)
measured = markers_extra.var.filter(like="measured_").fillna(False).astype(bool)
markers_extra.var = measured.assign(n_datasets=measured.sum(1).values)
markers_extra.uns["datasets"] = sorted(c.removeprefix("measured_") for c in measured.columns)
markers_extra.write_h5ad(out / "markers_unshared.h5ad")
log(f"markers outside the shared genes: {markers_extra.n_vars} written with the datasets that measured each")
sc.pp.highly_variable_genes(adata)
sc.tl.pca(adata, random_state=0)
sc.pp.neighbors(adata, random_state=0)
sc.tl.umap(adata, random_state=0)
adata.obsm["X_umap_unintegrated"] = adata.obsm["X_umap"]  # kept: the scVI UMAP below overwrites X_umap
sc.pp.highly_variable_genes(
    adata, n_top_genes=2000, flavor="cell_ranger", batch_key=batch_key
)
adata.var.to_csv(out / "genes.tsv", sep="\t")
adata_hvg = adata[:, adata.var["highly_variable"]].copy()
adata_scvi = adata_hvg.copy()
scvi.model.SCVI.setup_anndata(adata_scvi, layer="counts", batch_key=batch_key)
model_scvi = scvi.model.SCVI(adata_scvi)
log(model_scvi)
max_epochs_scvi = np.min([round((20000 / adata.n_obs) * 400), 400])
log(f"max_epochs_scvi {max_epochs_scvi}")
# scvi-tools' epoch rule gives 9 epochs for the largest tissue (parenchyma), while its default KL warm-up spans 400 epochs
# (KL weight 0.02 at the end). Instead: per-epoch validation on the default 10% split, early stopping on validation ELBO
# (default patience 45, min_delta 0), KL warm-up over 20 epochs and no stopping before epoch 40, so the KL weight is 1 well
# before training stops; max_epochs 400 (the rule's own cap)
model_scvi.train(
    max_epochs=400,
    early_stopping=True,
    early_stopping_monitor="elbo_validation",
    early_stopping_warmup_epochs=40,
    check_val_every_n_epoch=1,
    plan_kwargs={"n_epochs_kl_warmup": 20},
)
hist = pd.concat(model_scvi.history.values(), axis=1)  # loss curves
hist.index.name = "epoch"
hist.to_csv(out / "scvi_history.tsv", sep="\t")
log(f"scVI trained {len(hist)} epochs; final kl_weight {hist.kl_weight.iloc[-1]:.3f}; best elbo_validation "
    f"{hist.elbo_validation.min():.3f} at epoch {int(hist.elbo_validation.astype(float).idxmin()) + 1}")
model_scvi.save(out / "scvi_model", overwrite=True)
adata_scvi.obsm["X_scVI"] = model_scvi.get_latent_representation()
sc.pp.neighbors(adata_scvi, use_rep="X_scVI", random_state=0)
sc.tl.umap(adata_scvi, random_state=0)

sc.tl.leiden(adata_scvi, flavor="igraph", n_iterations=2, random_state=0)
sc.tl.leiden(
    adata_scvi, key_added="leiden_res0_25", resolution=0.25, flavor="igraph", n_iterations=2, random_state=0
)
sc.tl.leiden(
    adata_scvi, key_added="leiden_res0_5", resolution=0.5, flavor="igraph", n_iterations=2, random_state=0
)
sc.tl.leiden(
    adata_scvi, key_added="leiden_res1", resolution=1.0, flavor="igraph", n_iterations=2, random_state=0
)

# the integrated embedding, UMAP and clusterings are carried to the full-gene object, which is written out
adata.obsm["X_scVI"] = adata_scvi.obsm["X_scVI"]
adata.obsm["X_umap"] = adata_scvi.obsm["X_umap"]
adata.obsp["connectivities"] = adata_scvi.obsp["connectivities"]
adata.obsp["distances"] = adata_scvi.obsp["distances"]
adata.uns["neighbors"] = adata_scvi.uns["neighbors"]
for k in ["leiden", "leiden_res0_25", "leiden_res0_5", "leiden_res1"]:
    adata.obs[k] = adata_scvi.obs[k]
adata.write_h5ad(out / "atlas.h5ad")
log(f"atlas: {adata.n_obs} cells, {adata.n_vars} genes, {adata.var.highly_variable.sum()} HVGs; "
    f"Leiden clusters: {adata.obs.leiden.nunique()} (res 1), {adata.obs.leiden_res0_5.nunique()} (0.5), {adata.obs.leiden_res0_25.nunique()} (0.25)")

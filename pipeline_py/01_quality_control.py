# Step 01: quality control -> ambient RNA correction -> doublet detection, one cohort per run.
# - QC limits per sample, in median absolute deviations (MAD): both sides for the count and gene metrics, the lower side only
#   for the share of counts in the top 20 genes; mitochondrial fraction 3 MADs above the median and above 8%.
# - Red-cell and mitochondrial genes are removed from the matrix right after QC (mitochondrial % computed first).
# - DecontX per library, with Cell Ranger's empty droplets as background where they exist, then scDblFinder per library
#   at an explicit expected rate, cut to within-donor doublets in pooled libraries; mode removed_by_authors skips both.
# - The gene filter runs once, on the merged object of each tissue (step 02).
# Usage: python 01_quality_control.py <dataset> [--stage qc | library [i] | merge]  (no --stage: all three in one process;
#   stages: see below)
# Output: $PIPELINE_OUT/py/datasets/<dataset>/01_quality_control/: cells.tsv (every labelled cell,
#   its metrics and the outcome of each filter), libraries.tsv, samples/<sample>.h5ad (X: the corrected counts; layer counts:
#   the counts before DecontX, only where DecontX ran)

from typing import Literal

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from rpy2.robjects import numpy2ri
from rpy2.robjects.conversion import localconverter
from scipy.sparse import csc_matrix
from scipy.special import logit
from scipy.stats import median_abs_deviation

import sys
from lib.config import DATASETS, DBL_RATE_PER_1K, INPUT_ROOT, OUTER_JOIN_COHORTS, RED_CELL_GENES, REF_DIR, dataset_dir, log

# Suppress verbose logging from Scanpy
sc.settings.verbosity = 0

sc.set_figure_params(dpi=80, facecolor="white", frameon=False)


import logging

import rpy2.rinterface_lib.callbacks as rcb
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri

rcb.logger.setLevel(logging.ERROR)


ro.r("suppressMessages({library(decontX); library(SingleCellExperiment)})")

ro.r("suppressMessages({library(scater); library(scDblFinder); library(SingleCellExperiment); library(BiocParallel)})")


def mad_thresholds(values: pd.Series, nmads: float) -> tuple[float, float]:
    """Thresholds `nmads` median absolute deviations below and above the median of `values`."""
    median, mad = np.median(values), median_abs_deviation(values)
    return median - nmads * mad, median + nmads * mad


def is_outlier(
    adata: ad.AnnData,
    metric: str,
    nmads: float,
    side: Literal["both", "upper"] = "both",
) -> pd.Series:
    """Flag the cells beyond the MAD thresholds of `metric`, on both sides or only above."""
    values = adata.obs[metric]
    lower, upper = mad_thresholds(values, nmads)
    return values > upper if side == "upper" else (values < lower) | (values > upper)


def qc_metrics(adata):  # per-cell metrics, computed per library (each cell's values depend only on its own counts)
    # mitochondrial genes
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    # ribosomal genes
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    # hemoglobin genes.
    adata.var["hb"] = adata.var_names.str.contains(r"^HB[ABDEGMQZ]\d*(?!\w)")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=[20], log1p=True
    )
    mt_fraction = (adata.obs["total_counts_mt"] + 1) / (adata.obs["total_counts"] + 2)
    adata.obs["logit_mt_fraction"] = logit(mt_fraction)
    return adata


def qc_flags(adata):  # MAD thresholds per sample; only adata.obs is read
    qc_filters = {
        "log1p_total_counts": (5, "both"),
        "log1p_n_genes_by_counts": (5, "both"),
        "pct_counts_in_top_20_genes": (5, "both"),
        "logit_mt_fraction": (3, "upper"),
    }

    flags = {
        metric: is_outlier(adata, metric, nmads, side)
        for metric, (nmads, side) in qc_filters.items()
    }
    # a high share of counts in the top 20 genes does not remove a cell: it marks secretory cells whose counts few transcripts
    # dominate (AT2, plasma, club). The metric and its two-sided flag are computed and saved
    adata.obs["top20_low"] = adata.obs["pct_counts_in_top_20_genes"] < mad_thresholds(adata.obs["pct_counts_in_top_20_genes"], 5)[0]
    adata.obs["outlier"] = (
        flags["log1p_total_counts"]
        | flags["log1p_n_genes_by_counts"]
        | adata.obs["top20_low"]  # only the lower side removes a cell
    )
    adata.obs["mt_outlier"] = flags["logit_mt_fraction"] & (adata.obs["pct_counts_mt"] > 8)
    for metric, flag in flags.items():  # keep each flag for the per-filter report
        adata.obs[f"flag_{metric}"] = flag
    log(f"Total number of cells: {adata.n_obs}")
    record = adata.obs.copy()  # keep the metrics of all cells for the report
    adata = adata[(~adata.obs.outlier) & (~adata.obs.mt_outlier)].copy()

    log(f"Number of cells after filtering of low quality cells: {adata.n_obs}")
    return adata, record


def ambient(adata, data_tod):  # DecontX, run once per 10x library (ambient RNA is shared by the library's samples)
    adata_pp = adata.copy()
    sc.pp.normalize_total(adata_pp, target_sum=1e4)
    sc.pp.log1p(adata_pp)
    sc.pp.pca(adata_pp, random_state=0)
    sc.pp.neighbors(adata_pp, random_state=0)
    sc.tl.leiden(
        adata_pp, key_added="soupx_groups", flavor="igraph", n_iterations=2, directed=False,
        random_state=0,
    )

    # Preprocess variables for SoupX
    adata.obs["soupx_groups"] = adata_pp.obs["soupx_groups"]
    del adata_pp
    cells = adata.obs_names
    genes = adata.var_names
    data = adata.X.T
    data_csc = data.tocsc()

    # Extract sparse components and cast to correct types
    x = data_csc.data.astype(np.float64)
    i = data_csc.indices.astype(np.int32)
    p = data_csc.indptr.astype(np.int32)
    dims = np.array(data_csc.shape, dtype=np.int32)

    with localconverter(ro.default_converter + pandas2ri.converter + numpy2ri.converter):
        ro.globalenv["x"] = x
        ro.globalenv["i"] = i
        ro.globalenv["p"] = p
        ro.globalenv["dims"] = dims

        ro.globalenv["genes"] = np.array(genes)
        ro.globalenv["cells"] = np.array(cells)
        ro.globalenv["soupx_groups"] = adata.obs["soupx_groups"].to_numpy()
        # the raw droplets are already subset to the cells' genes
        ro.globalenv["has_tod"] = data_tod is not None  # deposited matrices have no raw droplets
        if data_tod is not None:
            data_tod_csc = data_tod.tocsc()
            ro.globalenv["x_tod"] = data_tod_csc.data.astype(np.float64)
            ro.globalenv["i_tod"] = data_tod_csc.indices.astype(np.int32)
            ro.globalenv["p_tod"] = data_tod_csc.indptr.astype(np.int32)
            ro.globalenv["dims_tod"] = np.array(data_tod_csc.shape, dtype=np.int32)
    ro.r("""
library(Matrix)

# Manually coerce types to avoid "array" class errors
x <- as.numeric(x)
i <- as.integer(i)
p <- as.integer(p)
dims <- as.integer(dims)

# Reconstruct sparse matrices
data <- new("dgCMatrix",
            Dim = dims,
            x = x,
            i = i,
            p = p)

# Assign row and column names
rownames(data) <- genes
colnames(data) <- cells

# DecontX with the clusters (z) and seed 12345
bg <- NULL
if (has_tod) {
  bg <- SingleCellExperiment(list(counts = new("dgCMatrix", Dim = as.integer(dims_tod), x = as.numeric(x_tod),
                                               i = as.integer(i_tod), p = as.integer(p_tod))))
}
sce <- decontX(SingleCellExperiment(list(counts = data)), z = soupx_groups, background = bg, seed = 12345)
out <- as(round(decontXcounts(sce)), "CsparseMatrix")
contamination <- sce$decontX_contamination
""")
    with localconverter(ro.default_converter + pandas2ri.converter + numpy2ri.converter):
        out_py = ro.conversion.rpy2py(ro.globalenv["out"])
        contamination = np.array(ro.globalenv["contamination"])  # DecontX's per-cell estimate

    x = np.array(out_py.slots["x"])
    i = np.array(out_py.slots["i"])
    p = np.array(out_py.slots["p"])
    shape = tuple(out_py.slots["Dim"])

    out_matrix = csc_matrix((x, i, p), shape=shape)
    adata.layers["counts"] = adata.X.copy()
    adata.X = out_matrix.T.tocsr()  # the corrected counts are
    # stored once, as X
    adata.obs["decontX_contamination"] = contamination
    return adata


# the gene filter is not applied per sample but once on the merged object of the tissue: joining samples with different
# gene sets would replace real counts with zeros, and scDblFinder selects its own features from the library's cells


def doublets(adata, dbr):  # scDblFinder, run once per 10x library
    data_mat = adata.X.T
    data_mat = adata.X.T.tocsc()

    x = data_mat.data.astype(np.float64)
    i = data_mat.indices.astype(np.int32)
    p = data_mat.indptr.astype(np.int32)
    dims = np.array(data_mat.shape, dtype=np.int32)

    with localconverter(ro.default_converter + numpy2ri.converter):
        ro.globalenv["x"] = x
        ro.globalenv["i"] = i
        ro.globalenv["p"] = p
        ro.globalenv["dims"] = dims
        ro.globalenv["dbr"] = dbr  # explicit expected doublet rate
    ro.r("""
x <- as.numeric(x)
i <- as.integer(i)
p <- as.integer(p)
dims <- as.integer(dims)

data_mat <- new("dgCMatrix", Dim = dims, x = x, i = i, p = p)
# cells with no counts in the features scDblFinder selects (selFeatures, its default nfeatures) are left out and returned in
# no_features: scDblFinder's per-cell size factor over those features is 0, which SparseArray division refuses. Repeated until
# none remain
rownames(data_mat) <- paste0("g", seq_len(nrow(data_mat))); colnames(data_mat) <- paste0("c", seq_len(ncol(data_mat)))
keep <- rep(TRUE, ncol(data_mat))
repeat {
  f <- selFeatures(SingleCellExperiment(list(counts = data_mat[, keep, drop = FALSE])), nfeatures = 1352)
  z <- Matrix::colSums(data_mat[f, keep, drop = FALSE]) == 0
  if (!any(z)) break
  keep[which(keep)[z]] <- FALSE
}
no_features <- which(!keep) - 1L
data_mat <- data_mat[, keep, drop = FALSE]
dimnames(data_mat) <- NULL

set.seed(123)
sce <- scDblFinder(SingleCellExperiment(list(counts = data_mat)), dbr = dbr)

doublet_score <- sce$scDblFinder.score
doublet_class <- sce$scDblFinder.class
""")
    doublet_score = np.array(ro.globalenv["doublet_score"])
    doublet_class = np.array(ro.r("as.character(doublet_class)"))
    no_features = np.array(ro.r("no_features"), dtype=int)  # cells left out before scDblFinder
    adata = adata[np.setdiff1d(np.arange(adata.n_obs), no_features)].copy() if len(no_features) else adata
    adata.uns["no_features"] = len(no_features)
    adata.obs["scDblFinder_score"] = doublet_score
    adata.obs["scDblFinder_class"] = doublet_class
    log(adata.obs.scDblFinder_class.value_counts().to_dict())
    return adata


# The steps above are run over the cohort's samples and libraries in three stages:
#   python 01_quality_control.py <dataset> --stage qc           A: per-cell metrics, MAD flags per sample
#   python 01_quality_control.py <dataset> --stage library [i]  B: library i (default: the index of the array task):
#                                                                   DecontX, expected doublet rate and check, scDblFinder
#   python 01_quality_control.py <dataset> --stage merge        C: cells.tsv, libraries.tsv, samples/*.h5ad
#   python 01_quality_control.py <dataset>                      A, B for every library, C, in one process
# QC needs a sample's cells from every library it was sequenced in, so the per-sample thresholds are stage A. Stage files
# go to out/stages/ and are removed after a successful merge.
import json
import os
import shutil

ds = sys.argv[1]
stage = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else "all"
mode = DATASETS.set_index("dataset").doublets[ds]
if mode not in ("single", "pooled_cleared", "removed_by_authors"):
    sys.exit(f"{ds}: doublet design '{mode}' is not supported (pipeline_py/datasets.tsv)")
# the expected multiplet rate of 10x's Single Cell 3' HT v3.1 chemistry, 0.4% per 1,000 cells recovered (user guide
# CG000419 Rev D, Cell Multiplexing, 'Cell Concentration' table, p. 29: ~0.8% at ~2,000 to ~24.0% at ~60,000; the same rate
# in CG000416 Rev D, p. 24, up to ~20,000), for the cohorts whose libraries Cell Ranger detected as "Single Cell 3' v3 HT"
# (only Jimenez2026); every other cohort uses scDblFinder's default, DBL_RATE_PER_1K
DBL_RATE_HT_PER_1K = 0.004
HT_COHORTS = ("Jimenez2026",)
libs = pd.read_csv(INPUT_ROOT / ds / "libraries.tsv", sep="\t", dtype=str, keep_default_na=False)
_ref = pd.read_csv(REF_DIR / "genes" / "genes.gtf.gz", sep="\t", comment="#", header=None, usecols=[2, 8], dtype=str)
_ref = _ref[_ref[2] == "gene"][8]  # GRCh38-2024-A genes in GTF order, which is Cell Ranger's feature order
# every gene is named by step 00's rule (reference/genes.tsv gene_name: the HGNC symbol of its Ensembl ID, else the
# reference's name, else the ID; unique), in the reference's order
_names = pd.read_csv(INPUT_ROOT.parent / "reference" / "genes.tsv", sep="\t", dtype=str).set_index("gene_id").gene_name
_ids = _ref.str.extract(r'gene_id "([^"]+)"')[0].values
assert set(_ids) == set(_names.index) and not _names.duplicated().any(), "reference/genes.tsv does not name every reference gene once"
REF_NAMES = pd.Series(_names.reindex(_ids).values, index=_ids)
_extra = INPUT_ROOT / ds / "extra_genes.tsv"   # the cohort's deposited genes kept outside the reference (step 00)
if _extra.exists():
    _e = pd.read_csv(_extra, sep="\t", dtype=str)
    REF_NAMES = pd.concat([REF_NAMES, pd.Series(_e.gene_name.values, index=_e.gene_id.values)])
    assert not REF_NAMES.index.duplicated().any() and not REF_NAMES.duplicated().any(), "extra_genes.tsv repeats a reference gene or name"
out = dataset_dir(ds, "01_quality_control")
(out / "samples").mkdir(parents=True, exist_ok=True)
st = out / "stages"  # intermediate files of the staged run
QC_VAR = ["n_cells_by_counts", "mean_counts", "log1p_mean_counts", "pct_dropout_by_counts", "total_counts",
          "log1p_total_counts"]  # gene-level columns of calculate_qc_metrics, which differ between samples


def read_library(L):  # the library's filtered matrix, cells with a donor label
    a = sc.read_10x_h5(L.filtered_h5)
    a.var_names = REF_NAMES[a.var.gene_ids].values  # named over the whole reference, so that a
    # cohort holding only some reference genes names them as the other cohorts do
    labelled = pd.read_csv(L.cells_tsv, sep="\t", dtype=str).set_index("barcode")
    a = a[a.obs_names.isin(labelled.index)].copy()
    a.obs = a.obs.join(labelled[["sample_id", "donor_id"]])
    a.obs["library"] = L.library
    a.obs_names = L.library + "_" + a.obs_names
    return a


def ambient_library(L, a):  # 2. ambient RNA correction of one library, on its QC-passed cells, raw droplets as background
    data_tod = None
    if L.raw_h5:
        raw = sc.read_10x_h5(L.raw_h5)
        raw.var_names = raw.var.gene_ids.values  # genes matched by Ensembl ID, not by symbol
        called = sc.read_10x_h5(L.filtered_h5).obs_names
        raw = raw[(~raw.obs_names.isin(called)) & (np.asarray(raw.X.sum(axis=1)).ravel() > 0)]  # empty droplets
        data_tod = raw[:, a.var.gene_ids.values].X.T
    a = ambient(a, data_tod)
    log(f"{L.library}: DecontX on {a.n_obs} cells, background {'none' if data_tod is None else data_tod.shape[1]}")
    return a


def doublets_library(L, a, lab, record):  # 3. doublets of one library, on its QC-passed, corrected cells with all genes
    empty = np.asarray(a.X.sum(axis=1)).ravel() == 0  # cells emptied by ambient correction
    record.loc[a.obs_names[empty], "empty_after_ambient"] = True
    a = a[~empty].copy()
    n_called = float(L.n_called)
    if mode == "removed_by_authors":  # deposited cells after the authors' doublet removal: no second pass
        record.loc[a.obs_names, "scDblFinder_class"] = "not_run_removed_by_authors"
        row = {"library": L.library, "mode": mode, "n_called": n_called, "n_called_source": L.n_called_source,
               "n_donors": lab.donor_id.nunique(), "sum_sq_donor_prop": np.nan, "dbr_used": np.nan,
               "n_empty_after_ambient": int(empty.sum()), "n_doublets": 0, "unlabelled_fraction": np.nan,
               "predicted_cross_donor": np.nan, "check": "n/a"}
        return a, row
    prop = lab.donor_id.value_counts(normalize=True)
    same_donor = float((prop ** 2).sum())
    rate_per_1k = DBL_RATE_HT_PER_1K if ds in HT_COHORTS else DBL_RATE_PER_1K
    total_rate = rate_per_1k * n_called / 1000
    dbr = total_rate * same_donor if mode == "pooled_cleared" else total_rate  # the rate cut to within-donor doublets
    # in pooled libraries whose cross-donor doublets were removed by the sample tags
    before = a.obs_names
    a = doublets(a, dbr)
    record.loc[before.difference(a.obs_names), "no_counts_in_dbl_features"] = True
    record.loc[a.obs_names, "scDblFinder_score"] = a.obs.scDblFinder_score
    record.loc[a.obs_names, "scDblFinder_class"] = a.obs.scDblFinder_class
    unlabelled = 1 - len(lab) / n_called
    cross = total_rate * (1 - same_donor) if mode == "pooled_cleared" else np.nan
    row = {"library": L.library, "mode": mode, "n_called": n_called, "n_called_source": L.n_called_source,
           "n_donors": len(prop), "sum_sq_donor_prop": round(same_donor, 4), "rate_per_1k": rate_per_1k, "dbr_used": round(dbr, 4),
           "n_empty_after_ambient": int(empty.sum()), "n_no_counts_in_dbl_features": int(a.uns["no_features"]),
           "n_doublets": int((a.obs.scDblFinder_class == "doublet").sum()),
           "unlabelled_fraction": round(unlabelled, 4), "predicted_cross_donor": round(cross, 4),
           "check": ("ok" if unlabelled >= cross else "FLAG") if mode == "pooled_cleared" else "n/a"}
    return a[a.obs.scDblFinder_class == "singlet"].copy(), row


def write_outputs(record, lib_rows, final):  # every labelled cell with each filter's outcome; one h5ad per sample (singlets)
    record["no_counts_in_dbl_features"] = record.no_counts_in_dbl_features.fillna(False).astype(bool)
    record["kept"] = record.scDblFinder_class.isin(["singlet", "not_run_removed_by_authors"])
    # Liegeois2022: its libraries were deposited with different gene lists (the authors removed genes detected in fewer than 3
    # cells per sample), so they are joined keeping every gene, zeros where a library lacks one; every other cohort keeps the
    # genes shared by its libraries
    res = (ad.concat(final, merge="same", join="outer", fill_value=0) if ds in OUTER_JOIN_COHORTS
           else ad.concat(final, merge="same"))
    if ds in OUTER_JOIN_COHORTS:  # merge="same" drops gene columns not identical in every library (a gene
        # absent from one library has none there); the gene table is rebuilt from the libraries' own, one row per gene
        allvar = pd.concat([f.var for f in final])
        allvar = allvar[~allvar.index.duplicated(keep="first")]
        if allvar.groupby(level=0).size().max() > 1 or not res.var_names.isin(allvar.index).all():
            sys.exit(f"{ds}: the libraries' gene tables do not give one row per gene")
        res.var = allvar.loc[res.var_names].copy()
    # red-cell and mitochondrial (chrM) genes removed from the matrix; the QC metrics above were computed with them. Listed in
    # excluded_genes.tsv
    genes_ref = pd.read_csv(INPUT_ROOT.parent / "reference" / "genes.tsv", sep="\t").set_index("gene_id")
    gid = res.var.gene_ids.astype(str)
    grp = np.where(gid.map(genes_ref.chrom).eq("chrM").values, "mitochondrial",
                   np.where(gid.map(genes_ref.gene_name).isin(RED_CELL_GENES).values, "red_cell", ""))
    pd.DataFrame({"gene_id": gid.values, "gene_name": res.var_names, "group": grp})[grp != ""].to_csv(
        out / "excluded_genes.tsv", sep="\t", index=False)
    res = res[:, grp == ""].copy()
    # cells left with no counts once these genes are removed (DecontX left them counts only in mitochondrial or red-cell genes)
    # are removed too, as the cells emptied by ambient correction are
    gone = np.asarray(res.X.sum(axis=1)).ravel() == 0
    record["empty_after_gene_removal"] = False
    record.loc[res.obs_names[gone], "empty_after_gene_removal"] = True
    record.loc[res.obs_names[gone], "kept"] = False
    res = res[~gone].copy()
    n_gone = record.groupby("library").empty_after_gene_removal.sum()
    for row in lib_rows:  # counted per library, as the other removals
        row["n_empty_after_gene_removal"] = int(n_gone.get(row["library"], 0))
    pd.DataFrame(lib_rows).to_csv(out / "libraries.tsv", sep="\t", index=False)
    cols = ["library", "sample_id", "donor_id", "total_counts", "n_genes_by_counts", "pct_counts_in_top_20_genes",
            "pct_counts_mt", "logit_mt_fraction", "pct_counts_ribo", "pct_counts_hb", "flag_log1p_total_counts",
            "flag_log1p_n_genes_by_counts", "flag_pct_counts_in_top_20_genes", "top20_low", "flag_logit_mt_fraction", "outlier",
            "mt_outlier", "decontX_contamination", "empty_after_ambient", "no_counts_in_dbl_features",
            "empty_after_gene_removal", "scDblFinder_score", "scDblFinder_class", "kept"]
    record[cols].rename_axis("cell_id").to_csv(out / "cells.tsv", sep="\t")
    for smp, idx in res.obs.groupby("sample_id", observed=True).indices.items():
        res[idx].copy().write_h5ad(out / "samples" / f"{smp}.h5ad")
    log(f"{ds}: {len(record)} labelled cells; QC removed {int((record.outlier | record.mt_outlier).sum())}, "
        f"empty after ambient {int(record.empty_after_ambient.sum())}, no counts in the doublet features "
        f"{int(record.no_counts_in_dbl_features.sum())}, empty after gene removal {int(record.empty_after_gene_removal.sum())}, doublets {int((record.scDblFinder_class == 'doublet').sum())}; "
        f"{int(record.kept.sum())} kept")


def new_record_columns(record):  # columns filled by the doublet step
    record["empty_after_ambient"] = False
    record["no_counts_in_dbl_features"] = False
    record["scDblFinder_score"] = np.nan
    record["scDblFinder_class"] = ""
    return record


def stage_qc():  # A. per-cell metrics library by library, then the MAD flags per sample over all its libraries
    shutil.rmtree(st, ignore_errors=True)  # a new run never mixes with the stage files of another run
    st.mkdir()
    obs = []
    for _, L in libs.iterrows():
        obs.append(qc_metrics(read_library(L)).obs)
        log(f"{L.library}: QC metrics of {len(obs[-1])} labelled cells")
    obs = pd.concat(obs)
    log(f"{ds}: {len(obs)} labelled cells in {len(libs)} libraries")
    records = [qc_flags(ad.AnnData(obs=obs.iloc[idx].copy()))[1]
               for smp, idx in obs.groupby("sample_id", observed=True).indices.items()]
    record = pd.concat(records)  # record order: samples in groupby order, then library and barcode order
    record.to_pickle(st / "qc_record.pkl")  # pickle keeps dtypes and exact values
    (st / "qc.done").write_text(json.dumps({"n_cells": len(record), "n_libraries": len(libs)}))


def stage_library(i):  # B. one library: ambient RNA correction and doublets
    L = libs.iloc[i]
    if not (st / "qc.done").exists():
        sys.exit(f"{ds}: stage A (qc) has not finished")
    rec_all = pd.read_pickle(st / "qc_record.pkl")
    record = rec_all[rec_all.library == L.library].copy()  # this library's cells in record order
    a = read_library(L)[record.index].copy()
    a = qc_metrics(a)  # var flags (mt, ribo, hb); per-cell values equal stage A's
    a.var = a.var.drop(columns=QC_VAR)  # gene-level QC columns differ between samples; not kept
    a.obs = record.loc[a.obs_names].copy()
    a = a[(~a.obs.outlier) & (~a.obs.mt_outlier)].copy()
    if mode == "removed_by_authors":  # no ambient RNA correction of cells the authors corrected
        a.obs["decontX_contamination"] = np.nan  # X holds the counts as deposited; no copy as a layer
    else:
        a = ambient_library(L, a)
    record = record.join(a.obs[["decontX_contamination"]])
    labelled = record.copy()
    record = new_record_columns(record)
    a, row = doublets_library(L, a, labelled, record)
    d = st / "libraries"
    d.mkdir(parents=True, exist_ok=True)
    record.to_pickle(d / f"{L.library}.record.pkl")
    pd.to_pickle(row, d / f"{L.library}.row.pkl")  # the libraries.tsv row as a dict (types kept)
    a.write_h5ad(d / f"{L.library}.singlets.h5ad", convert_strings_to_categoricals=False)  # obs as in memory
    (d / f"{L.library}.done").write_text(json.dumps({"n_record": len(record), "n_singlets": a.n_obs}))  # written last
    log(f"{L.library}: stage B done, {len(record)} labelled cells, {a.n_obs} singlets")


def stage_merge():  # C. refuses to run unless every library's stage B output is present and complete
    d = st / "libraries"
    missing = []
    for _, L in libs.iterrows():
        done = d / f"{L.library}.done"
        files = [d / f"{L.library}.{x}" for x in ("record.pkl", "row.pkl", "singlets.h5ad")]
        absent = [f.name for f in [done] + files if not f.exists()]
        if absent:
            missing.append(f"{L.library}: missing {', '.join(absent)}")
            continue
        n = json.loads(done.read_text())
        if len(pd.read_pickle(files[0])) != n["n_record"] or ad.read_h5ad(files[2], backed="r").n_obs != n["n_singlets"]:
            missing.append(f"{L.library}: outputs do not match its .done counts")
    if missing:
        sys.exit(f"{ds}: merge refused, {len(missing)} problem(s): " + "; ".join(missing[:20]))
    rec_all = pd.read_pickle(st / "qc_record.pkl")
    record = pd.concat([pd.read_pickle(d / f"{L.library}.record.pkl") for _, L in libs.iterrows()])
    if len(record) != len(rec_all) or not record.index.isin(rec_all.index).all():
        sys.exit(f"{ds}: merge refused, library records do not cover stage A's cells")
    record = record.loc[rec_all.index]  # stage A's row order
    lib_rows = [pd.read_pickle(d / f"{L.library}.row.pkl") for _, L in libs.iterrows()]
    final = [ad.read_h5ad(d / f"{L.library}.singlets.h5ad") for _, L in libs.iterrows()]
    write_outputs(record, lib_rows, final)
    shutil.rmtree(st)  # stage files duplicate the outputs; removed once the merge has written them
    log(f"{ds}: stage files removed")


if stage == "all":
    stage_qc()
    for i in range(len(libs)):
        stage_library(i)
    stage_merge()
elif stage == "qc":
    stage_qc()
elif stage == "library":
    k = sys.argv.index("--stage") + 2
    stage_library(int(sys.argv[k]) if len(sys.argv) > k else int(os.environ["SLURM_ARRAY_TASK_ID"]))
elif stage == "merge":
    stage_merge()
else:
    sys.exit(f"unknown stage {stage}")

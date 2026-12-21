# Step 04, one tissue per run: scIB metrics of the scVI latent space against the unintegrated representation, batch the 10x
# library (the integration batch), labels the final cell labels of step 03; for the tissue as a whole, and within each
# cohort and each condition, to show whether integration keeps the biology in every context. No later step uses the result.
# Five metrics (scib-metrics): ASW_label, ASW_label/batch, PCR_batch, isolated_label_silhouette and graph_conn; Batch = mean
# of ASW_label/batch, PCR_batch and graph_conn, Bio = mean of ASW_label and isolated_label_silhouette, Overall = 0.4 Batch +
# 0.6 Bio.
# Usage: python 04_integration_metrics.py <tissue>   (ATLAS_RUN=<folder of 02_integration.py>; METRICS_N=<cells in the
#        sample>, default 200000; after step 03, which gives the labels)
# Input: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/atlas.h5ad (obs library, dataset, condition; obsm X_pca, X_scVI),
#        03_annotation/cells_manual_annotation.tsv.gz
# Output: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/04_integration_metrics/: metrics.tsv (the five metrics and Batch,
#         Bio, Overall, one row per scope (tissue, each cohort, each condition) and representation, with the scope's
#         cells, libraries and labels), sample.tsv (the cells of the sample, with batch, label, cohort and condition)
import os
import sys
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scib_metrics
from scib_metrics.nearest_neighbors import pynndescent

from lib.config import BLOOD_EXCLUDED_FROM_DE, DATASETS, OUT_ROOT, log

TISSUE = sys.argv[1]
if TISSUE not in set(DATASETS.tissue):
    sys.exit(f"tissue {TISSUE} is not in pipeline_py/datasets.tsv")
run = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
out = run / "04_integration_metrics"
out.mkdir(parents=True, exist_ok=True)
N = int(os.environ.get("METRICS_N", "200000"))
n_jobs = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))

# Unintegrated: X_pca of step 02, the PCA of the unintegrated highly variable genes. Labels: the final cell types, the cells
# excluded at annotation left out. Batch: the integration batch
with h5py.File(run / "atlas.h5ad", "r") as f:
    obs = ad.io.read_elem(f["obs"])[["library", "dataset", "condition"]].copy()
    emb = {k: f["obsm"][k][:] for k in ("X_pca", "X_scVI")}
labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
obs["cell_type"] = labels["manual_celltype_annotation"].reindex(obs.index)
keep = (obs.cell_type.notna() & ~obs.cell_type.isin(BLOOD_EXCLUDED_FROM_DE)).values  # unlabelled cells and blood platelet complexes left out
# a random sample of the cells (seed 42): the silhouette scores take time quadratic in the cells
rng = np.random.default_rng(42)
idx = np.sort(rng.choice(np.flatnonzero(keep), size=min(N, int(keep.sum())), replace=False))
smp = obs.iloc[idx].astype(str)
smp.rename_axis("cell_id").to_csv(out / "sample.tsv", sep="\t")
reps = {"Unintegrated": emb["X_pca"][idx], "scVI": emb["X_scVI"][idx]}
log(f"sample: {len(smp)} of {int(keep.sum())} labelled cells, {smp.library.nunique()} libraries, "
    f"{smp.cell_type.nunique()} cell types; Unintegrated X_pca {reps['Unintegrated'].shape[1]} dims, "
    f"scVI {reps['scVI'].shape[1]} dims")

# the scopes: the tissue, each cohort (its own libraries) and each condition (all cohorts), each on the cells of the sample
# in that scope; a metric that needs two batches or two labels is left empty where the scope has one
scopes = {("tissue", TISSUE): np.ones(len(smp), bool)}
scopes.update({("cohort", c): (smp.dataset == c).values for c in sorted(smp.dataset.unique())})
scopes.update({("condition", c): (smp.condition == c).values for c in sorted(smp.condition.unique())})

rows = []  # one row per scope and representation
for (kind, name_s), m in scopes.items():
    lab, bat = pd.factorize(smp.cell_type[m])[0], pd.factorize(smp.library[m])[0]  # integer codes, as scib-metrics takes them
    two_b, two_l = len(set(bat)) > 1, len(set(lab)) > 1
    for name, Xall in reps.items():
        X = Xall[m]  # the scope's cells
        t0 = time.time()
        r = {}
        r["ASW_label"] = scib_metrics.silhouette_label(X, lab) if two_l else np.nan  # scib silhouette, rescaled to [0, 1]
        r["ASW_label/batch"] = scib_metrics.silhouette_batch(X, lab, bat) if two_b else np.nan  # scib silhouette_batch
        # the 50-component PCA of the unintegrated data stands for the pre-integration data (the full matrix does not fit dense)
        r["PCR_batch"] = scib_metrics.pcr_comparison(reps["Unintegrated"][m], X, bat, scale=True) if two_b else np.nan
        r["isolated_label_silhouette"] = scib_metrics.isolated_labels(X, lab, bat) if two_l else np.nan  # silhouette-based, as scib's
        # the neighbour graph is computed on the embedding with 15 neighbours (pynndescent)
        r["graph_conn"] = scib_metrics.graph_connectivity(pynndescent(X, n_neighbors=15, random_state=0, n_jobs=n_jobs), lab)
        rows.append({"scope": kind, "name": name_s, "representation": name, "cells": int(m.sum()),
                     "libraries": len(set(bat)), "labels": len(set(lab)), **{k: float(v) for k, v in r.items()}})
        log(f"{kind} {name_s} / {name}: {time.time() - t0:.0f} s, " + ", ".join(f"{k} {v:.3f}" for k, v in r.items()))
metrics = pd.DataFrame(rows)

# Batch, Bio and Overall on the unscaled metrics
metrics["Batch"] = metrics[["ASW_label/batch", "PCR_batch", "graph_conn"]].mean(axis=1)
metrics["Bio"] = metrics[["ASW_label", "isolated_label_silhouette"]].mean(axis=1)
metrics["Overall"] = 0.4 * metrics["Batch"] + 0.6 * metrics["Bio"]
metrics.to_csv(out / "metrics.tsv", sep="\t", index=False, float_format="%.4f")
log("\n" + metrics.round(4).to_string())

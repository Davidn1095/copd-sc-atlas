# Step 07: gene set enrichment of every comparison and of every group meta-analysis, per DE cell type, with fgsea
# (fgseaMultilevel) on the MSigDB 2025.1 Hallmark collection.
#   - ranking statistic: step 05's moderated t per comparison and DE cell type; for a group meta-analysis of step 06, its
#     Wald z (pooled Hedges' g / SE);
#   - gene sets: the Hallmark collection of a frozen MSigDB 2025.1 table (data/references/msigdb/msigdb.2025.1.Hs.rds, not
#     distributed here; its MD5 is in msigdb.2025.1.Hs.rds.md5);
#   - fgseaMultilevel with minSize 5, fgsea's defaults otherwise, set.seed(42) before each call, run serially; its padj is BH
#     over the sets of one unit and cell type. A set fgsea cannot score (pval NA) keeps NES and padj NA;
#   - one run per unit and cell type; a cell type where GSEA cannot run (no set with 5 genes) is recorded, and fgsea's
#     warnings are kept.
# Usage: python 07_gene_sets.py <tissue>   (ATLAS_RUN=<folder of 02_integration.py>, default 02_integration)
# Input: 05_differential_expression/<comparison>/de_all_cell_types.tsv, 06_meta_analysis/<group>/meta.tsv.gz,
#        pipeline_py/inputs/comparisons.tsv
# Output: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/07_gene_sets/
#   gsea.tsv.gz      per unit (comparison or group meta-analysis), DE cell type and Hallmark set: NES, BH-adjusted p, genes ranked
#   not_run.tsv      units and cell types where GSEA did not run, with the reason
#   warnings.tsv     fgsea's warnings per unit and cell type
import hashlib
import os
import sys

import numpy as np
import pandas as pd
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri

from lib.config import DATASETS, OUT_ROOT, REPO, comparisons, log

TISSUE = sys.argv[1]
if TISSUE not in set(DATASETS.tissue):
    sys.exit(f"tissue {TISSUE} is not in pipeline_py/datasets.tsv")
R = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
out = R / "07_gene_sets"; out.mkdir(parents=True, exist_ok=True)
CACHE = REPO / "data" / "references" / "msigdb" / "msigdb.2025.1.Hs.rds"
md5 = (REPO / "data" / "references" / "msigdb" / "msigdb.2025.1.Hs.rds.md5").read_text().split()[0]
assert hashlib.md5(CACHE.read_bytes()).hexdigest() == md5, "MSigDB cache MD5 differs"
# the frozen Hallmark collection, as one list of unique genes per set; fgsea in R
ro.r(f'''suppressPackageStartupMessages(library(fgsea))
m <- readRDS("{CACHE}")
H <- lapply(split(m$db_gene_symbol[m$gs_collection == "H"], m$gs_name[m$gs_collection == "H"]), unique)
run_fgsea <- function(stat, gene) {{
  msg <- character(0); names(stat) <- gene; set.seed(42)
  r <- withCallingHandlers(fgseaMultilevel(pathways = H, stats = stat, minSize = 5, BPPARAM = BiocParallel::SerialParam()),
    warning = function(w) {{ msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") }},
    message = function(m) invokeRestart("muffleMessage"))
  list(data.frame(set = r$pathway, nes = r$NES, padj = r$padj), msg)
}}''')
log(f"fgsea {ro.r('as.character(packageVersion(\"fgsea\"))')[0]}, {int(ro.r('length(H)')[0])} Hallmark sets")
CMP = comparisons(); CMP = CMP[CMP.tissue == TISSUE]
units = {}
for c in CMP.comparison:  # step 05's moderated t per comparison
    f = R / "05_differential_expression" / c / "de_all_cell_types.tsv"
    if f.exists():
        d = pd.read_csv(f, sep="\t").rename(columns={"variable": "gene"})
        units[("comparison", c)] = d[["cell_type", "gene", "stat"]]
gt = R / "06_meta_analysis" / "groups.tsv"
if gt.exists():
    for g in pd.read_csv(gt, sep="\t").query("analysis == 'meta-analysis'").group:  # each group meta-analysis's Wald z
        d = pd.read_csv(R / "06_meta_analysis" / g / "meta.tsv.gz", sep="\t")
        units[("meta-analysis", g)] = d.assign(stat=d.g / d.se)[["cell_type", "gene", "stat"]]
rows, skipped, warns = [], [], []
for (kind, name), t in units.items():
    t = t[np.isfinite(t.stat)]
    for ct, d in t.groupby("cell_type"):
        d = d.drop_duplicates("gene")  # one unit and cell type
        res, msg = ro.globalenv["run_fgsea"](ro.FloatVector(d.stat.to_numpy(float)), ro.StrVector(d.gene.astype(str).to_numpy()))
        with (ro.default_converter + pandas2ri.converter).context():
            r = ro.conversion.rpy2py(res)
        warns += [dict(unit_type=kind, unit=name, cell_type=ct, warning=str(w)[:300]) for w in msg]
        if not len(r):
            skipped.append(dict(unit_type=kind, unit=name, cell_type=ct, reason="no Hallmark set with at least 5 ranked genes")); continue
        rows.append(pd.DataFrame({"unit_type": kind, "unit": name, "cell_type": ct, "set": r["set"].astype(str).values,
                                  "nes": pd.to_numeric(r["nes"]).values, "padj": pd.to_numeric(r["padj"]).values, "genes_ranked": len(d)}))
    log(f"{kind} {name}: done")
G = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
G.to_csv(out / "gsea.tsv.gz", sep="\t", index=False, float_format="%.5g")
pd.DataFrame(skipped, columns=["unit_type", "unit", "cell_type", "reason"]).to_csv(out / "not_run.tsv", sep="\t", index=False)
pd.DataFrame(warns, columns=["unit_type", "unit", "cell_type", "warning"]).to_csv(out / "warnings.tsv", sep="\t", index=False)
log(f"{TISSUE}: {len(units)} units, {len(G)} set results, {int((G.padj < 0.05).sum()) if len(G) else 0} at BH < 0.05; "
    f"{len(skipped)} not run; {len(warns)} fgsea warnings")

# Step 06: the comparisons of a group combined per DE cell type and gene, and the sensitivity analyses of those
# meta-analyses. The effect is Hedges' g of step 05's limma-voom fits with its variance over the group's comparisons, pooled
# with DerSimonian-Laird random effects (lib/meta.py).
# Main mode, one tissue per run: one random-effects meta-analysis per group of comparisons of pipeline_py/inputs/comparisons.tsv
# that share the same tissue sources (explant vs organ donor, resection vs resection, ...) and per group of contrasts between
# cases (GOLD 2 vs GOLD 1) with at least MIN_COMPARISONS comparisons, and, for parenchyma, the overall reference: every main
# comparison of the tissue together (each donor once). A group with fewer comparisons is listed in groups.tsv and reported per
# comparison from step 05. Comparisons with role "sensitivity" enter only the sensitivity mode.
# Sensitivity mode (parenchyma; Cochrane Handbook chapter 10, section 10.14), per group with a meta-analysis, these runs:
#   loo_<comparison>   leave one comparison out (its full table is written for step 08's pi1)
#   <sensitivity comparison>   a comparison with role "sensitivity" in place of the group's comparison of the same cohort
#                      (Zhang2025_g2g1_ua, UA controls only, for Zhang2025_g2g1)
#   age, smoking       the comparisons with an age- or smoking-adjusted fit of step 05 (DE_DESIGN_AGE=1, DE_DESIGN_SMOKING=1)
#                      replaced by it; a cell type not fitted with the covariate leaves that comparison out there
# with the effect stability of the main significant pairs in every run (tested, significant with the same sign, same sign,
# the run's pooled g); a run where the pair has fewer than MIN_COMPARISONS comparisons is "not tested".
# The model and the inclusion rule (DE cell types tested in at least MIN_COMPARISONS comparisons, genes tested in at least
# MIN_COMPARISONS of them) are in pipeline_py/lib/meta.py, shared with step 08.
# Usage: python 06_meta_analysis.py <tissue>                  main mode
#        python 06_meta_analysis.py parenchyma --sensitivity  sensitivity mode, after the main mode
#        (ATLAS_RUN=<folder of 02_integration.py>, default 02_integration)
# Input: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/05_differential_expression{,_age,_smoking}/<comparison>/de_all_cell_types.tsv,
#        pipeline_py/inputs/comparisons.tsv
# Output, main: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/06_meta_analysis/<group>/
#   meta.tsv.gz (per DE cell type and gene: k comparisons, pooled g, SE, Wald z, p and its BH within cell type, tau^2,
#     Q, Q p, I^2, comparisons up and down, share agreeing with the pooled sign, each comparison's g), cell_types.tsv
#     (comparisons per DE cell type, included or not); groups.tsv (every group of the tissue: comparisons, meta-analysis or per
#     comparison)
# Output, sensitivity: results/meta_analysis_sensitivity/<group>/
#   runs.tsv        per run: comparisons, pairs, significant, main significant pairs tested, significant with the same sign,
#                   same sign, Spearman correlation of the pooled g with the main analysis
#   sig_pairs.tsv   the main significant pairs with each run's pooled g and adjusted p
#   and $PIPELINE_OUT/.../06_meta_analysis/<group>/leave_one_out/<comparison>.tsv.gz (each leave-one-out meta-analysis, full
#   precision, read by step 08)
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

from lib.config import DATASETS, OUT_ROOT, REPO, comparisons, log
from lib.meta import MIN_COMPARISONS, meta_by_cell_type, read_de

TISSUE = sys.argv[1]
if TISSUE not in set(DATASETS.tissue):
    sys.exit(f"tissue {TISSUE} is not in pipeline_py/datasets.tsv")
SENSITIVITY = sys.argv[2:] == ["--sensitivity"]
if sys.argv[2:] and not SENSITIVITY:
    sys.exit("usage: 06_meta_analysis.py <tissue> [--sensitivity]")
run = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
out_root = run / "06_meta_analysis"
KEY = ["cell_type", "gene"]
CMP = comparisons()

if not SENSITIVITY:
    out_root.mkdir(parents=True, exist_ok=True)
    C = CMP[(CMP.tissue == TISSUE) & CMP.role.isin(["main", "between_cases", "direct", "source_effect"])]
    GROUPS = {g: list(d.comparison) for g, d in C.groupby("group", sort=False)}
    if TISSUE == "parenchyma":  # the overall reference (main comparisons, each donor once)
        GROUPS["reference_all_main"] = list(C[C.role == "main"].comparison)
    rows = []
    for group, cs in GROUPS.items():
        if len(cs) < MIN_COMPARISONS:  # too few comparisons: per comparison (step 05's tables)
            rows.append(dict(group=group, comparisons=",".join(cs), n=len(cs), analysis="per comparison"))
            log(f"{TISSUE} {group}: {len(cs)} comparison(s), no meta-analysis")
            continue
        out = out_root / group
        out.mkdir(parents=True, exist_ok=True)
        pc = pd.concat(t for t in (read_de(run, c) for c in cs) if t is not None)
        meta, n_ct = meta_by_cell_type(pc, details=True, log=log, label=group)
        pd.DataFrame({"comparisons": n_ct, "included": n_ct >= MIN_COMPARISONS}).rename_axis("cell_type").to_csv(out / "cell_types.tsv", sep="\t")
        meta.to_csv(out / "meta.tsv.gz", sep="\t", index=False, float_format="%.6g")
        rows.append(dict(group=group, comparisons=",".join(cs), n=len(cs), analysis="meta-analysis",
                         pairs=len(meta), significant=int((meta.adj_p_value < 0.05).sum()) if len(meta) else 0))
        log(f"{TISSUE} {group}: {len(meta)} cell type x gene meta-analyses, "
            f"{int((meta.adj_p_value < 0.05).sum()) if len(meta) else 0} with adjusted p < 0.05")
    pd.DataFrame(rows).to_csv(out_root / "groups.tsv", sep="\t", index=False)
    log("done")
    sys.exit()

# ---- sensitivity mode
if TISSUE != "parenchyma":
    sys.exit("06_meta_analysis.py --sensitivity: parenchyma only")
OUT = REPO / "results" / "meta_analysis_sensitivity"
OUT.mkdir(parents=True, exist_ok=True)
COHORT = CMP.set_index("comparison").cohort
SENS = CMP[(CMP.tissue == TISSUE) & (CMP.role == "sensitivity")]
groups = pd.read_csv(out_root / "groups.tsv", sep="\t")
groups = groups[groups.analysis == "meta-analysis"]


def meta(pc):
    return meta_by_cell_type(pc)[0][KEY + ["k", "g", "se", "p_value", "adj_p_value"]]


for g in groups.itertuples():
    cs = g.comparisons.split(",")
    base = pd.concat(t for t in (read_de(run, c) for c in cs) if t is not None)
    M = meta(base)
    S = M[M.adj_p_value < 0.05][KEY + ["k", "g", "adj_p_value"]].copy()
    runs = {f"loo_{c}": [x for x in cs if x != c] for c in cs}
    swaps = {}  # a sensitivity comparison in place of its group's comparison of the same cohort
    for s in SENS[SENS.group == g.group].itertuples():
        same = [c for c in cs if COHORT.get(c) == s.cohort]
        if len(same) == 1:
            runs[s.comparison] = [s.comparison if c == same[0] else c for c in cs]; swaps[s.comparison] = same[0]
    rows = [dict(run="main", comparisons=",".join(cs), pairs=len(M), significant=int((M.adj_p_value < 0.05).sum()), main_sig_tested=len(S),
                 main_sig_still_sig_same_sign=len(S), main_sig_same_sign=len(S), rho_g=1.0)]
    loo_dir = out_root / g.group / "leave_one_out"

    def record(name, pc, used):
        A = meta(pc)
        if name.startswith("loo_"):  # full precision, read back exactly by step 08
            loo_dir.mkdir(parents=True, exist_ok=True)
            A.to_csv(loo_dir / f"{name[4:]}.tsv.gz", sep="\t", index=False)
        x = S[KEY + ["g"]].merge(A[KEY + ["g", "adj_p_value", "k"]], on=KEY, how="left", suffixes=("", "_run"))
        y = M[KEY + ["g"]].merge(A[KEY + ["g"]], on=KEY, suffixes=("", "_run"))
        S[f"{name}_g"] = x.g_run.values; S[f"{name}_adj_p"] = x.adj_p_value.values
        rows.append(dict(run=name, comparisons=",".join(used), pairs=len(A), significant=int((A.adj_p_value < 0.05).sum()),
                         main_sig_tested=int(x.g_run.notna().sum()),
                         main_sig_still_sig_same_sign=int(((x.adj_p_value < 0.05) & (np.sign(x.g_run) == np.sign(x.g))).sum()),
                         main_sig_same_sign=int((np.sign(x.g_run) == np.sign(x.g)).sum()),
                         rho_g=float(stats.spearmanr(y.g, y.g_run).statistic) if len(y) > 2 else np.nan))
    for name, used in runs.items():
        if len(used) < MIN_COMPARISONS:
            rows.append(dict(run=name, comparisons=",".join(used), pairs=0, significant=0, main_sig_tested=0, main_sig_still_sig_same_sign=0,
                             main_sig_same_sign=0, rho_g=np.nan, note=f"fewer than {MIN_COMPARISONS} comparisons"))
            continue
        pc = pd.concat(t for t in (read_de(run, c) for c in used) if t is not None)
        record(name, pc, used)
        if name in swaps:
            rows[-1]["note"] = f"{name} in place of {swaps[name]}"
    for sens in ("age", "smoking"):
        alt = {c: read_de(run, c, f"_{sens}") for c in cs}
        repl = [c for c, t in alt.items() if t is not None]
        pc = pd.concat([alt[c] if alt[c] is not None else read_de(run, c) for c in cs])
        record(sens, pc, [f"{c} ({sens}-adjusted)" if c in repl else c for c in cs])
        rows[-1]["note"] = (f"{sens}-adjusted: {', '.join(repl)}" if repl else f"no comparison with a {sens}-adjusted fit")
    out = OUT / g.group; out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / "runs.tsv", sep="\t", index=False, float_format="%.4g")
    S.to_csv(out / "sig_pairs.tsv", sep="\t", index=False, float_format="%.4g")
    log(f"{g.group}: {len(S)} main significant pairs; runs: " + "; ".join(f"{r['run']} {r['main_sig_still_sig_same_sign']}" for r in rows[1:]))
log("done")

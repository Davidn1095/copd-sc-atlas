# Step 08: agreement between cohorts, from the differential expression of step 05. The unit is a main comparison of
# pipeline_py/inputs/comparisons.tsv ("cohort" below means comparison); main comparisons share no donors.
#   (a) coincidence: per gene and DE cell type (a "pair"), the cohorts in which it is significant (BH < 0.05) with the same
#       direction. The lung cohorts (parenchyma, distal airway, BAL) share the HLCA labels, so a pair can coincide across
#       lung tissues; the two blood cohorts share their own labels and coincide only with each other. A pair significant in
#       both directions counts its larger direction and is flagged (conflict).
#   (b) replication between cohorts, Storey's pi1: for each ordered pair of cohorts of the same group (A discovery, B
#       replication), the pairs significant in A and tested in B, a one-sided p-value in B in the direction of A's effect
#       from limma's moderated t, p = P(T_df > sign(log2FC_A) * t_B) on df.total, and pi1 = 1 - pi0 from those p-values.
#   (c) margin: for each parenchyma cohort, the same pi1 of its significant pairs in the random-effects meta-analysis of the
#       other parenchyma cohorts of its group (the leave-one-out tables of step 06's sensitivity mode, full precision), p from
#       the meta-analysis' Wald z (pooled g / SE).
# pi0: qvalue's pi0est() (lib/pi0est.R; Storey and Tibshirani 2003) with pi0.method "bootstrap" (Storey, Taylor and Siegmund
#   2004, qvalue's closed form) and the default lambda grid 0.05-0.95 truncated at the largest p-value (pi0est stops when
#   max(p) < max(lambda)); at least 4 lambda values, else not estimable.
# Minimum p-values per estimate: MIN_P (50; 20 and 100 reported as sensitivity). Intervals: 95% percentile bootstrap,
#   B = 1000 resamples of genes (all of a gene's pairs together), seed 42; in the tables only.
# Usage: python 08_agreement.py            (ATLAS_RUN=<folder of 02_integration.py>, default 02_integration)
# Input: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/05_differential_expression/<cohort>/de_all_cell_types.tsv (every tissue);
#        06_meta_analysis/groups.tsv and <group>/leave_one_out/<comparison>.tsv.gz (parenchyma, step 06 --sensitivity)
# Output: results/replication/
#   coincidence_pairs.tsv    every pair significant in at least one cohort: cohorts tested, significant up and down, the
#                            coinciding cohorts and their tissues, within or across tissues, conflict
#   coincidence_summary.tsv  pairs by number of coinciding cohorts, within one tissue or across tissues, with the number of
#                            cohorts that tested them
#   pi1_pairs.tsv            per ordered cohort pair: shared DE cell types, p-values (pairs) and genes, pi1, bootstrap 95%
#                            interval, lambda range, estimable at 20, 50 and 100 p-values
#   pi1_loo_meta.tsv         per parenchyma cohort: pi1 of its significant pairs in the meta-analysis of the others
import os

import numpy as np
import pandas as pd
import rpy2.robjects as ro
from rpy2.robjects import numpy2ri
from scipy import stats

from lib.config import OUT_ROOT, PIPELINE_DIR, REPO, comparisons, log
from lib.meta import MIN_COMPARISONS as MIN_META

RUN = os.environ.get("ATLAS_RUN", "02_integration")
OUT = REPO / "results" / "replication"; OUT.mkdir(parents=True, exist_ok=True)
GROUP = {"parenchyma": "lung", "distal_airway": "lung", "bal": "lung", "blood": "blood"}
MIN_P, MIN_ALT = 50, (20, 100)
B, SEED, ALPHA = 1000, 42, 0.05

# ---- pi0est (qvalue 2.15.0) and the bootstrap over genes, in R
ro.r["source"](str(PIPELINE_DIR / "lib" / "pi0est.R"))
ro.r("""
pi1_est <- function(p) {
  L <- seq(0.05, 0.95, 0.05); L <- L[L <= max(p)]
  if (length(L) < 4) return(c(NA, NA))
  c(1 - pi0est(p, lambda = L, pi0.method = "bootstrap")$pi0, max(L))
}
pi1_boot <- function(p, g, B, seed) {
  set.seed(seed); idx <- split(seq_along(p), g); n <- length(idx)
  vapply(seq_len(B), function(b) pi1_est(p[unlist(idx[sample.int(n, n, replace = TRUE)], use.names = FALSE)])[1], 0)
}
""")
def pi1(p, genes):
    p = np.asarray(p, float)
    if len(p) < 4: return np.nan, np.nan, np.nan, np.nan
    with (ro.default_converter + numpy2ri.converter).context():
        est, lmax = ro.r["pi1_est"](p)
        bt = np.asarray(ro.r["pi1_boot"](p, ro.StrVector(list(genes)), B, SEED))
    lo, hi = np.nanpercentile(bt, [2.5, 97.5]) if np.isfinite(bt).any() else (np.nan, np.nan)
    return est, lo, hi, lmax

# ---- per-cohort DE: tested = finite statistic and p-value; significant = BH < 0.05
de = []
CMP = comparisons()
MAIN = CMP[CMP.role == "main"]  # the main comparisons, every tissue
for r in MAIN.itertuples():
    f = OUT_ROOT / "tissues" / r.tissue / RUN / "05_differential_expression" / r.comparison / "de_all_cell_types.tsv"
    d = pd.read_csv(f, sep="\t", usecols=["variable", "log_fc", "lfcSE", "stat", "df_total", "p_value", "adj_p_value", "cell_type"])
    d = d[np.isfinite(d.stat) & np.isfinite(d.p_value)].rename(columns={"variable": "gene"})
    de.append(d.assign(cohort=r.comparison, tissue=r.tissue, group=GROUP[r.tissue]))
de = pd.concat(de, ignore_index=True)
de["sig"] = de.adj_p_value < ALPHA
de["dir"] = np.sign(de.log_fc).astype(int)
log("cohorts", de.cohort.nunique(), "| tested pairs", len(de), "| significant", int(de.sig.sum()))

# ---- (a) coincidence
key = ["group", "cell_type", "gene"]
t = de.groupby(key).agg(tested=("cohort", "nunique")).reset_index()
s = de[de.sig]
up = s[s.dir > 0].groupby(key).agg(n_up=("cohort", "nunique"), up_cohorts=("cohort", lambda z: ",".join(sorted(z))),
                                   up_tissues=("tissue", lambda z: ",".join(sorted(set(z))))).reset_index()
dn = s[s.dir < 0].groupby(key).agg(n_down=("cohort", "nunique"), down_cohorts=("cohort", lambda z: ",".join(sorted(z))),
                                   down_tissues=("tissue", lambda z: ",".join(sorted(set(z))))).reset_index()
C = up.merge(dn, on=key, how="outer").merge(t, on=key, how="left")
for c in ("n_up", "n_down"): C[c] = C[c].fillna(0).astype(int)
for c in ("up_cohorts", "down_cohorts", "up_tissues", "down_tissues"): C[c] = C[c].fillna("")
C["direction"] = np.where(C.n_up >= C.n_down, "up", "down")
C["coincide"] = C[["n_up", "n_down"]].max(axis=1)
C["cohorts"] = np.where(C.direction == "up", C.up_cohorts, C.down_cohorts)
C["tissues"] = np.where(C.direction == "up", C.up_tissues, C.down_tissues)
C["span"] = np.where(C.coincide < 2, "one cohort", np.where(C.tissues.str.contains(","), "across tissues", "within one tissue"))
C["conflict"] = (C.n_up > 0) & (C.n_down > 0)
C = C.sort_values(["coincide", "group", "cell_type", "gene"], ascending=[False, True, True, True])
C.to_csv(OUT / "coincidence_pairs.tsv", sep="\t", index=False)
C["k"] = np.where(C.coincide >= 4, "4+", C.coincide.astype(str))
summ = C.groupby(["group", "k", "span"]).agg(pairs=("gene", "size"), conflict=("conflict", "sum"),
                                              tested_median=("tested", "median"), tested_min=("tested", "min"),
                                              tested_max=("tested", "max")).reset_index()
tested_dist = C.groupby(["group", "k", "tested"]).size().rename("pairs").reset_index()
summ.to_csv(OUT / "coincidence_summary.tsv", sep="\t", index=False)
tested_dist.to_csv(OUT / "coincidence_tested.tsv", sep="\t", index=False)
log("coincidence\n" + summ.to_string(index=False))

# ---- (b) pi1 per ordered cohort pair
rows = []
for g, dg in de.groupby("group"):
    cs = sorted(dg.cohort.unique())
    for a in cs:
        A = dg[(dg.cohort == a) & dg.sig][["cell_type", "gene", "dir"]]
        for b in cs:
            if a == b: continue
            Bt = dg[dg.cohort == b][["cell_type", "gene", "stat", "df_total"]]
            shared = sorted(set(dg[dg.cohort == a].cell_type) & set(Bt.cell_type))
            x = A.merge(Bt, on=["cell_type", "gene"])
            p = stats.t.sf(x.dir * x.stat, x.df_total)   # moderated t on df.total
            est, lo, hi, lmax = pi1(p, x.gene) if len(x) else (np.nan,) * 4
            rows.append(dict(group=g, discovery=a, replication=b, shared_cell_types=len(shared), discovery_significant=len(A),
                             p_values=len(x), genes=x.gene.nunique(), pi1=est, ci_low=lo, ci_high=hi, lambda_max=lmax,
                             **{f"estimable_{m}": bool(len(x) >= m and np.isfinite(est)) for m in sorted((MIN_P,) + MIN_ALT)}))
P = pd.DataFrame(rows)
P.to_csv(OUT / "pi1_pairs.tsv", sep="\t", index=False, float_format="%.4g")
log("pi1 pairs: shared cell types in", int((P.shared_cell_types > 0).sum()), "of", len(P),
    "| estimable at", {m: int(P[f"estimable_{m}"].sum()) for m in sorted((MIN_P,) + MIN_ALT)})

# ---- (c) margin: parenchyma comparisons against the leave-one-out meta-analysis of the others of their group (step 06's
# sensitivity mode writes each leave-one-out table at full precision; read back exactly)
rows = []
G05 = pd.read_csv(OUT_ROOT / "tissues" / "parenchyma" / RUN / "06_meta_analysis" / "groups.tsv", sep="\t")
G05 = G05[(G05.analysis == "meta-analysis") & ~G05.group.isin(["reference_all_main", "gold2_vs_gold1"])]   # groups of main comparisons
for grp in G05.itertuples():
  cs = grp.comparisons.split(",")
  for c in cs:
    if len(cs) - 1 < MIN_META: continue
    L = pd.read_csv(OUT_ROOT / "tissues" / "parenchyma" / RUN / "06_meta_analysis" / grp.group / "leave_one_out" / f"{c}.tsv.gz",
                    sep="\t", float_precision="round_trip")
    A = de[(de.cohort == c) & de.sig][["cell_type", "gene", "dir"]]
    y = A.merge(L, on=["cell_type", "gene"])
    p = stats.norm.sf(y.dir * y.g / y.se)   # pooled g / SE
    est, lo, hi, lmax = pi1(p, y.gene) if len(y) else (np.nan,) * 4
    rows.append(dict(group=grp.group, cohort=c, discovery_significant=len(A), p_values=len(y), genes=y.gene.nunique(), pi1=est, ci_low=lo,
                     ci_high=hi, lambda_max=lmax, **{f"estimable_{m}": bool(len(y) >= m and np.isfinite(est)) for m in sorted((MIN_P,) + MIN_ALT)}))
M = pd.DataFrame(rows)
M.to_csv(OUT / "pi1_loo_meta.tsv", sep="\t", index=False, float_format="%.4g")
log("pi1 against the leave-one-out meta-analyses\n" + M.to_string(index=False))

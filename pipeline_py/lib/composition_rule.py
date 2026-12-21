# Attempt selection for the scCODA fits of step 10 (main fits and reference refits).
#   1. The default target first; when it has more than MAX_DIV_DEFAULT divergences, refits at 0.85, 0.90 and 0.95 (the
#      sequence stops at the first attempt that passes convergence with 0 divergences).
#   2. An attempt passes when the maximum split R-hat over every sampled site is below RHAT_MAX and the minimum effective
#      sample size is at least ESS_MIN (Vehtari et al. 2021, Bayesian Analysis 16:667-718, section 3.2: at least 50 per
#      split chain, one chain split in two; Stan diagnostics guide: bulk ESS above 100 times the number of chains).
#   3. Among the attempts that pass: the first with 0 divergences in the sequence, otherwise the one with fewest divergences
#      (the earlier on a tie). No attempt passes: the fit is not usable; no further seeds, chains or targets are tried.
#   The acceptance rate is reported only.
# Usage: python composition_rule.py <fit folder> --next    prints "next <target>", "select <target>" or "not_usable" for the
#                                                          attempts saved so far
#        python composition_rule.py <fit folder> --apply   writes selection.tsv and copies the selected attempt's tables into
#                                                          the fit folder
# A fit folder holds attempts/<target>/{effects,fit,diagnostics,...}.tsv, one folder per attempt (default, 0.85, 0.90, 0.95).
import shutil
import sys
from pathlib import Path

import pandas as pd

SEQUENCE = ["default", "0.85", "0.90", "0.95"]
MAX_DIV_DEFAULT = 5
RHAT_MAX = 1.01
ESS_MIN = 100


def attempts(fit_dir):
    rows = []
    for t in SEQUENCE:
        f = Path(fit_dir) / "attempts" / t / "diagnostics.tsv"
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t").set_index("diagnostic").value
        rh = max(float(v) for k, v in d.items() if k.startswith("max_rhat_"))
        es = min(float(v) for k, v in d.items() if k.startswith("min_ess_"))
        rows.append(dict(target=t, divergences=int(float(d["divergences"])), max_rhat=rh, min_ess=es,
                         acceptance=float(d["mean_accept_prob"]), passes=bool(rh < RHAT_MAX and es >= ESS_MIN)))
    return pd.DataFrame(rows)


def decide(fit_dir):
    """('next', target) while the sequence must go on, else ('select', target) or ('not_usable', None)."""
    A = attempts(fit_dir)
    if A.empty or A.target.iloc[0] != "default":
        return "next", "default"
    seq = ["default"] if A.divergences.iloc[0] <= MAX_DIV_DEFAULT else SEQUENCE
    A = A[A.target.isin(seq)]
    for t in seq:
        r = A[A.target == t]
        if r.empty:
            return "next", t
        if r.passes.iloc[0] and r.divergences.iloc[0] == 0:
            return "select", t
    P = A[A.passes]
    if P.empty:
        return "not_usable", None
    return "select", P.sort_values("divergences", kind="stable").target.iloc[0]


def apply(fit_dir):
    fit_dir = Path(fit_dir); what, t = decide(fit_dir)
    if what == "next":
        sys.exit(f"{fit_dir}: attempt {t} missing, the sequence is not complete")
    A = attempts(fit_dir); A["selected"] = A.target == t
    A.insert(0, "status", "usable" if what == "select" else "not usable")
    A.to_csv(fit_dir / "selection.tsv", sep="\t", index=False)
    if what == "select":
        for f in (fit_dir / "attempts" / t).glob("*.tsv"):
            shutil.copy2(f, fit_dir / f.name)
    return what, t


if __name__ == "__main__":
    d, mode = sys.argv[1], sys.argv[2]
    if mode == "--next":
        what, t = decide(d); print(what if t is None else f"{what} {t}")
    elif mode == "--apply":
        what, t = apply(d); print(what if t is None else f"{what} {t}")
    else:
        sys.exit("usage: composition_rule.py <fit folder> --next|--apply")

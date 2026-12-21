# The random-effects meta-analysis of steps 06 and 08.
# dl(): DerSimonian-Laird (DerSimonian and Laird 1986, Control Clin Trials 7:177-188) for many genes at once, the same
# computation as MetaDE 1.0.5's MetaDE.ES(meta.method = "REM"): Q with inverse-variance weights, tau2 = max(0, (Q - (k - 1)) /
# (sum w - sum w^2 / sum w)), weights 1 / (v + tau2), mu and its variance 1 / sum w, Wald z and a two-sided normal p (MetaDE
# computes 2 (1 - pnorm(|z|)), which reaches 0 below about 1e-16; here the exact tail). bh(): Benjamini-Hochberg.
# meta_by_cell_type(): the effect is Hedges' g of step 05 (lib/gsema_g.py) and its variance eq. 5 over the group's comparisons
# that tested the gene (v = 1/nE + 1/nC + gbar^2 / (2 N), gbar the mean g); DE cell types tested in at least MIN_COMPARISONS
# comparisons, and within them genes tested in at least MIN_COMPARISONS; BH within cell type.
# read_de(): step 05's results of one comparison, rows without g or p dropped.
import numpy as np
import pandas as pd
from scipy import stats

from lib.gsema_g import g_variance

MIN_COMPARISONS = 2  # at least 2 comparisons per cell type and per gene


def dl(Y, V):
    # Y, V: genes x comparisons (NaN where untested). tau^2 by DerSimonian-Laird, the pooled estimate with random-effects
    # weights, its SE and Wald z p; Cochran's Q and I^2 with the inverse-variance (fixed-effect) weights
    m = ~np.isnan(Y)
    k = m.sum(1)
    y, v = np.where(m, Y, 0.0), np.where(m, V, 1.0)
    w0 = np.where(m, 1 / v, 0.0)
    mu0 = (w0 * y).sum(1) / w0.sum(1)
    Q = (w0 * (y - mu0[:, None]) ** 2).sum(1)
    c = w0.sum(1) - (w0 ** 2).sum(1) / w0.sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        tau2 = np.where(k > 1, np.maximum(0, (Q - (k - 1)) / c), 0.0)
        w = np.where(m, 1 / (v + tau2[:, None]), 0.0)
        mu = (w * y).sum(1) / w.sum(1)
        se = 1 / np.sqrt(w.sum(1))
        I2 = np.where((k > 1) & (Q > 0), np.clip((Q - (k - 1)) / Q, 0, 1), np.nan)
    return pd.DataFrame({"k": k, "estimate": mu, "se": se, "z": mu / se, "p_value": 2 * stats.norm.sf(np.abs(mu / se)), "tau2": tau2,
                         "Q": Q, "Q_p_value": np.where(k > 1, stats.chi2.sf(Q, np.maximum(k - 1, 1)), np.nan), "I2": I2})


def bh(p):
    p = np.asarray(p, float); q = np.full(len(p), np.nan); ok = ~np.isnan(p)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return q


def read_de(run, comparison, sens=""):
    """step 05's table of one comparison (sens: "", "_age" or "_smoking"); None when that fit does not exist"""
    f = run / f"05_differential_expression{sens}" / comparison / "de_all_cell_types.tsv"
    if not f.exists():
        return None
    return (pd.read_csv(f, sep="\t").assign(comparison=comparison).rename(columns={"variable": "gene"})
            .dropna(subset=["g", "p_value"]))


def meta_by_cell_type(pc, details=False, log=None, label=""):
    """the meta-analysis of the comparisons in pc (step 05 rows of several comparisons): per included DE cell type, dl() on
    Hedges' g of the genes tested in at least MIN_COMPARISONS comparisons, with the variance of eq. 5 over those comparisons,
    BH within cell type. details=True adds the direction counts and the per-comparison g (step 06's meta.tsv.gz). Returns the
    table (pooled g, its SE, z, p, BH, tau^2, Q, I^2) and the comparisons per cell type"""
    n_ct = pc.groupby("cell_type").comparison.nunique()
    out = []
    for ct in sorted(n_ct.index[n_ct >= MIN_COMPARISONS]):
        d = pc[pc.cell_type == ct]
        G = d.pivot(index="gene", columns="comparison", values="g")
        keep = G.notna().sum(1) >= MIN_COMPARISONS
        G = G[keep]
        if G.empty:
            continue
        nn = d.groupby("comparison")[["n_case", "n_control"]].first().reindex(G.columns)
        V = g_variance(G.to_numpy(), nn.n_case.to_numpy(float), nn.n_control.to_numpy(float))   # eq. 5 over the group's comparisons
        r = dl(G.to_numpy(), V).rename(columns={"estimate": "g"})
        r.insert(0, "gene", G.index)
        r.insert(0, "cell_type", ct)
        r["adj_p_value"] = bh(r.p_value)  # BH within cell type
        if details:
            sgn = np.sign(G.to_numpy())
            r["comparisons_up"] = np.nansum(sgn > 0, 1)
            r["comparisons_down"] = np.nansum(sgn < 0, 1)
            r["direction_agreement"] = np.where(r.g > 0, r.comparisons_up, r.comparisons_down) / r.k
            r = pd.concat([r.reset_index(drop=True), G.add_prefix("g_").reset_index(drop=True)], axis=1)
        if log:
            log(f"  {label} {ct}: {G.shape[1]} comparisons, {len(r)} genes in >= {MIN_COMPARISONS}; {int((r.adj_p_value < 0.05).sum())} "
                f"with adjusted p < 0.05; median tau2 {np.median(r.tau2):.3f}, median I2 {np.nanmedian(r.I2):.2f}")
        out.append(r)
    cols = ["cell_type", "gene", "k", "g", "se", "z", "p_value", "tau2", "Q", "Q_p_value", "I2", "adj_p_value"]
    return (pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=cols)), n_ct

# Hedges' g' and its variance, the published two-group form (GSEMA's effect size; Villatoro-Garcia, Jurado-Bascon and
# Carmona-Saez 2026, IEEE TCBB 23:101, doi 10.1109/TCBBIO.2025.3635882, eqs. 2, 4 and 5). Step 05 writes g and its
# single-comparison variance per gene; step 06 pools g with the variance of eq. 5 over the group's comparisons.
# limma's stdev.unscaled is not used: under voom's weights t u = coef / sigma, with sigma the residual SD of an observation of
# weight 1, not a standardised effect, whereas t sqrt(1/nE + 1/nC) is about coef over the SD of a typical observation, Cohen's
# d. t is limma's moderated t and df its df.total.
import numpy as np


def cohen_d_prime(t, df, n_e, n_c):
    t, df, n_e, n_c = (np.asarray(x, dtype=float) for x in (t, df, n_e, n_c))
    return (n_e + n_c) * t / (np.sqrt(n_e * n_c) * np.sqrt(df))         # eq. 4: d' = (nE + nC) t / (sqrt(nE nC) sqrt(df))


def hedges_j(n_e, n_c):
    n_e, n_c = np.asarray(n_e, dtype=float), np.asarray(n_c, dtype=float)
    return 1 - 3 / (4 * (n_e + n_c - 2) - 1)                            # eq. 2: J = 1 - 3 / (4 (nE + nC - 2) - 1)


def hedges_g(t, df, n_e, n_c):
    return hedges_j(n_e, n_c) * cohen_d_prime(t, df, n_e, n_c)          # eq. 2: g' = J d'


def g_variance(G, n_e, n_c):
    # G: genes x cohorts (g'), NaN where a cohort did not test the gene; n_e, n_c: donors per group of each cohort
    G = np.asarray(G, dtype=float)
    n_e, n_c = np.asarray(n_e, dtype=float), np.asarray(n_c, dtype=float)
    gbar = np.nanmean(G, axis=1, keepdims=True)                         # eq. 5: gbar, mean g' over the cohorts that tested the gene
    v = 1 / n_e + 1 / n_c + gbar ** 2 / (2 * (n_e + n_c))               # eq. 5: v = 1/nE + 1/nC + gbar^2 / (2 N)
    return np.where(np.isnan(G), np.nan, v)                             # defined only where the cohort tested the gene

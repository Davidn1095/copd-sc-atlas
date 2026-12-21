# The scCODA fit of step 10, shared by its main fits and its reference refits.
import anndata as ad
import h5py
import numpy as np
import pandas as pd
import numpyro.infer.mcmc as numpyro_mcmc
from numpyro.diagnostics import effective_sample_size, split_gelman_rubin

CASE, CONTROL = "copd", "healthy"  # the conditions of step 00
COND = f"C(condition, Treatment('{CONTROL}'))"  # condition coded against the controls (patsy's default base is "copd")
COV = f"{COND}[T.{CASE}]"  # the COPD effect's covariate name
FDR = 0.2

# numpyro's "diverging" field is collected with pertpy's extra fields (pertpy tracks potential energy, number of steps, step
# size and acceptance only); collecting a field does not change the sampling
_run = numpyro_mcmc.MCMC.run


def _run_with_divergences(self, *args, extra_fields=(), **kwargs):
    return _run(self, *args, extra_fields=tuple(extra_fields) + ("diverging",), **kwargs)


numpyro_mcmc.MCMC.run = _run_with_divergences


def atlas_cells(run, tissue, de_cell_type, log=None):
    """The atlas's cell table (no expression) with step 03's manual labels, each label's DE cell type (cells without one left
    out), donors in the contrast only (one sample per donor)"""
    with h5py.File(run / "atlas.h5ad", "r") as f:  # only the cell table is read (backed mode still loads the layers)
        obs = ad.io.read_elem(f["obs"])[["dataset", "donor_id", "condition", "in_contrast", "inferred_sex"]].copy()
    obs = obs[obs.in_contrast.astype(bool) & obs.condition.isin([CASE, CONTROL])]
    labels = pd.read_csv(run / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0)
    obs["label"] = labels["manual_celltype_annotation"].reindex(obs.index)
    obs["cell_type"] = de_cell_type(tissue, obs["label"]).values
    if log:
        left_out = obs[obs.cell_type.isna()].label.fillna("unlabelled").value_counts()
        log(f"{tissue}: cells without a DE cell type left out: " + "; ".join(f"{k} {v}" for k, v in left_out.items()))
    obs = obs[obs.cell_type.notna()]
    obs["cohort"] = obs.pop("dataset").astype(str)  # cohort, the combined fit's covariate
    obs["donor"] = obs.cohort + ":" + obs.donor_id.astype(str)  # donor IDs made unique across cohorts
    obs["sex"] = obs.pop("inferred_sex").astype(str)  # inferred donor sex, as in the DE design
    return obs[["cohort", "donor", "condition", "sex", "cell_type"]].astype(str)


def fit_cells(obs, donors, comps):
    """The cells of the donors of these comparisons (one comparison, or a group's), arms coded as COPD and
    control, the comparison as the combined fit's covariate"""
    d = donors[donors.comparison.isin(comps)]
    d = d.assign(donor=d.cohort + ":" + d.donor_id)
    c = obs.drop(columns=["cohort", "condition"]).merge(d[["donor", "comparison", "arm"]], on="donor")
    c["cohort"] = c.pop("comparison"); c["condition"] = c.pop("arm").map({"case": CASE, "control": CONTROL})
    return c[["cohort", "donor", "condition", "sex", "cell_type"]].astype(str)


def load(model, cells):
    """The model's data, one sample per donor"""
    return model.load(
        ad.AnnData(obs=cells.copy()),  # the fit's cells, without expression
        type="cell_level",
        generate_sample_level=True,
        cell_type_identifier="cell_type",
        sample_identifier="donor",  # one sample per donor
        covariate_obs=["condition", "sex", "cohort"],  # covariates of the formula; cohort for the combined fit
    )


def fit(model, data, formula, reference, nuts_kwargs):
    """cells 31, 36 and 38: prepare, NUTS (rng_key 42), FDR, credible effects; the effects of the COPD covariate with their
    SD from the MCMC samples (pertpy misaligns its SD column) and a credible flag"""
    data = model.prepare(data, modality_key="coda", formula=formula, reference_cell_type=reference)
    model.run_nuts(data, modality_key="coda", rng_key=42, **nuts_kwargs)
    model.set_fdr(data, FDR)
    params = data["coda"].uns["scCODA_params"]
    beta = np.asarray(params["mcmc"]["samples"]["beta"])  # draws x covariates x cell types
    credible = model.credible_effects(data, modality_key="coda")
    effects = data["coda"].varm[f"effect_df_{COV}"].copy()  # after set_fdr: at FDR 0.2, not pertpy's default 0.05
    effects["SD"] = beta[:, params["covariate_names"].index(COV), :].std(axis=0, ddof=1)
    effects["credible"] = np.where(credible.xs(COV, level="Covariate").reindex(effects.index).values, "yes", "no")
    effects.index.name = "cell_type"
    return data, params, credible, effects


def diagnostics(model, params, fit_name, target):
    """Sampler diagnostics: one chain, so R-hat is the split R-hat of that chain; per
    sampled site the maximum R-hat and minimum effective sample size over its non-constant elements, and the same for the
    condition effects (beta, condition covariate)"""
    ef = model.mcmc.get_extra_fields()
    samples = model.mcmc.get_samples(group_by_chain=True)
    steps = np.asarray(ef["num_steps"])
    diag = {"fit": fit_name, "target_accept_prob": target, "num_chains": model.mcmc.num_chains, "num_samples": steps.size,
            "divergences": int(np.asarray(ef["diverging"]).sum()), "mean_accept_prob": float(np.asarray(ef["accept_prob"]).mean()),
            "step_size": float(np.asarray(ef["adapt_state.step_size"]).mean()),
            "tree_depth_saturated_frac": float((steps >= 2 ** 10 - 1).mean()),  # numpyro's default maximum tree depth, 10
            "median_num_steps": float(np.median(steps))}
    for site, x in samples.items():
        x = np.asarray(x); xs = x.reshape(x.shape[0], x.shape[1], -1); keep = xs.std(axis=(0, 1)) > 0
        diag[f"max_rhat_{site}"] = float(np.nanmax(split_gelman_rubin(xs[:, :, keep]))) if keep.any() else np.nan
        diag[f"min_ess_{site}"] = float(np.nanmin(effective_sample_size(xs[:, :, keep]))) if keep.any() else np.nan
        if site == "beta":  # chains x draws x covariates x cell types: the condition effects
            b = x[:, :, params["covariate_names"].index(COV), :]; k = b.std(axis=(0, 1)) > 0
            diag["max_rhat_condition_effects"] = float(np.nanmax(split_gelman_rubin(b[:, :, k]))) if k.any() else np.nan
            diag["min_ess_condition_effects"] = float(np.nanmin(effective_sample_size(b[:, :, k]))) if k.any() else np.nan
    return pd.Series(diag).to_frame("value").rename_axis("diagnostic")

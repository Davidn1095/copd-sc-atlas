# Step 10: cell-type composition, COPD against controls, with scCODA (pertpy), one fit per comparison and one combined fit per
# group of main comparisons, and the reference sensitivity of those fits. The fit itself is in lib/sccoda_fit.py.
# Units: the donors of each comparison of pipeline_py/inputs/comparisons.tsv (arms in inputs/comparison_donors.tsv, coded as
# COPD and control), cell types at the DE level (cells without one left out). Formula sex + condition (sex dropped when one
# level, as in step 05), comparison + sex + condition for a combined fit; condition coded against the controls; NUTS with
# pertpy's defaults (10,000 samples after 1,000 warmup, rng_key 42); FDR 0.2.
# Reference cell type: pertpy's automatic choice, made once per tissue on every donor of the tissue in the contrast and used
# in every fit of that tissue; a fit where that cell type is absent from 5% or more of its donors takes its own automatic
# choice, recorded.
# Sampler: pertpy's default step-size target (numpyro's 0.8); the attempt of each fit is chosen by lib/composition_rule.py
# (default first, 0.85, 0.90, 0.95 when the default has more than 5 divergences, an attempt accepted only with split
# R-hat < 1.01 and ESS >= 100); TARGET_ACCEPT_FIT and TARGET_ACCEPT_REFIT hold the selected attempts that are not the
# default; SCCODA_TARGET_ACCEPT sets the target of one run during the search.
# Reference sensitivity: the references of a tissue are pertpy's ranking by dispersion among cell types absent from fewer than
# 5% of the tissue's donors and of the fits' donors, the main reference first, at most one per lineage (lung: HLCA level 2,
# level 3 for myeloid and lymphoid cells; blood: BLOOD_LINEAGE), six at most. Refitted: the parenchyma group fits and
# Adams2020 (REF_FITS) and every other fit with a credible effect; a reference absent from 5% or more of a comparison's donors
# is not fitted there; a refit that is not usable is left out of "credible with every reference".
# Usage: python 10_composition.py <tissue> <fit>                       one main fit (a comparison or combined_<group>)
#        python 10_composition.py <tissue> --summary                   after the tissue's main fits: composition.tsv
#        python 10_composition.py <tissue> --references choose         the references (references.tsv)
#        python 10_composition.py <tissue> --references list           the refits to run, "fit reference" per line
#        python 10_composition.py <tissue> <fit> --reference <ref>     one refit (reference with "_" for spaces)
#        python 10_composition.py <tissue> --references summary        after the refits: reference_sensitivity.tsv
#        (ATLAS_RUN=<folder of 02_integration.py>, default 02_integration; references: parenchyma and blood)
# Input: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/atlas.h5ad (obs only), 03_annotation/cells_manual_annotation.tsv.gz,
#        pipeline_py/inputs/comparisons.tsv and comparison_donors.tsv, pipeline_py/reference/hlca_hierarchy.tsv
# Output: $PIPELINE_OUT/py/tissues/<tissue>/<ATLAS_RUN>/10_composition/
#   <fit>/effects.tsv          per cell type: pertpy's effect table at FDR 0.2 (final parameter, HDI, SD from the MCMC
#                               samples, inclusion probability, expected sample, log2 fold change), credible (yes/no)
#   <fit>/credible_effects.tsv  pertpy's credible effects of every covariate of the fit
#   <fit>/fit.tsv              formula, reference and how it was chosen, the fit's own automatic choice, donors per
#                               group, cells, cell types, threshold probability, acceptance rate
#   <fit>/cell_counts.tsv      cells per donor and cell type
#   <fit>/diagnostics.tsv      sampler diagnostics: divergences, acceptance, step size, tree depth, R-hat and ESS
#   <fit>/figures/             boxplots, stacked barplot, effects barplot
#   composition.tsv            (--summary) every fit's effects: fit, cell type, reference, usable, target, effects, credible
# and .../10_composition_references/
#   references.tsv             (--references choose) every cell type: share of donors without it (tissue and each fit),
#                               dispersion, lineage, rank, chosen (yes/no)
#   <fit>/<reference>/effects.tsv, fit.tsv, diagnostics.tsv   one refit
#   reference_sensitivity.tsv  (--references summary) per fit and cell type: references with a credible effect / references
#                               tested (the cell type itself left out), sign, main log2 fold change and the range over the
#                               references, credible with every usable reference (yes/no), references not usable or absent
#   diagnostics.tsv            (--references summary) every refit's sampler diagnostics

import logging
import warnings

logging.getLogger("matplotlib").setLevel(logging.WARNING)
warnings.filterwarnings("ignore")
warnings.simplefilter("ignore")

import inspect  # numpyro's default step-size target
import os  # run folder
import sys  # tissue, fit and mode on the command line

import anndata as ad  # the cell table is read into an AnnData without expression
import matplotlib

matplotlib.use("Agg")  # plots are written to files
import numpy as np
import pandas as pd
import pertpy as pt
from numpyro.infer import NUTS  # its default step-size target

from lib import sccoda_fit as sf  # the fit shared by main fits and refits
from lib.config import DATASETS, HLCA_HIERARCHY, OUT_ROOT, comparison_donors, comparisons, de_cell_type, log, save_figure
from lib.meta import MIN_COMPARISONS  # the minimum of the combined fit


TISSUE, ARGS = sys.argv[1], sys.argv[2:]  # see Usage
if TISSUE not in set(DATASETS.tissue):
    sys.exit(f"tissue {TISSUE} is not in pipeline_py/datasets.tsv")
run = OUT_ROOT / "tissues" / TISSUE / os.environ.get("ATLAS_RUN", "02_integration")
out_root = run / "10_composition"
ref_root = run / "10_composition_references"  # the refits
CMPS = comparisons()  # the fits are comparisons
CMPS = CMPS[(CMPS.tissue == TISSUE) & (CMPS.role != "sensitivity")]
COMPS = list(CMPS.comparison)
_main = CMPS[CMPS.role == "main"]
# a combined fit per group of at least MIN_COMPARISONS main comparisons, in parenchyma and blood, and the control comparison
# group of parenchyma (role source_effect)
MAIN_GROUP_FITS = {f"combined_{g}": list(d.comparison) for g, d in _main.groupby("group") if len(d) >= MIN_COMPARISONS} if TISSUE in ("parenchyma", "blood") else {}
_src = CMPS[CMPS.role == "source_effect"]
GROUP_FITS = {**MAIN_GROUP_FITS, **({f"combined_{g}": list(d.comparison) for g, d in _src.groupby("group") if len(d) >= MIN_COMPARISONS}
                                    if TISSUE == "parenchyma" else {})}
TARGET_ACCEPT_DEFAULT = inspect.signature(NUTS).parameters["target_accept_prob"].default
TARGET_ACCEPT_FIT = {  # the selected main attempts that are not the default
    "bal/Liegeois2022": 0.95, "blood/Heo2025": 0.85, "blood/Jimenez2026": 0.95, "distal_airway/Rustam2023_od": 0.95,
    "parenchyma/Bui2021": 0.90, "parenchyma/Huang2022": 0.85, "parenchyma/Li2023": 0.95, "parenchyma/Li2023_g2g1": 0.90,
    "parenchyma/Villasenor2023_res": 0.95, "parenchyma/Wang2023": 0.90, "parenchyma/Watanabe2022": 0.95,
    "parenchyma/Zhang2025_g4_g12": 0.85, "parenchyma/combined_resection_vs_resection": 0.85,
}
TARGET_ACCEPT_REFIT = {  # the selected refits that are not the default (parenchyma; combined
    "Adams2020/B cells": 0.85, "combined_resection_vs_resection/B cells": 0.85,  # resection with AT2: not usable)
    "combined_resection_vs_resection/Non-classical monocytes": 0.95,
}


def target(key, table):  # the run's step-size target (SCCODA_TARGET_ACCEPT during the search)
    t = float(os.environ.get("SCCODA_TARGET_ACCEPT", table.get(key, TARGET_ACCEPT_DEFAULT)))
    return t, ({} if t == TARGET_ACCEPT_DEFAULT else {"target_accept_prob": t})


# ==== --summary: every main fit of the tissue in one table
if ARGS == ["--summary"]:
    fits = [f for f in COMPS + list(GROUP_FITS) if (out_root / f / "effects.tsv").exists()]
    missing = [f for f in COMPS if f not in fits]
    if missing:
        sys.exit(f"no effects for {', '.join(missing)}: run their fits first")
    rows = []
    for f in fits:
        e = pd.read_csv(out_root / f / "effects.tsv", sep="\t")
        e.insert(0, "fit", f)
        e.insert(2, "reference", pd.read_csv(out_root / f / "fit.tsv", sep="\t").reference.iloc[0])
        sel = pd.read_csv(out_root / f / "selection.tsv", sep="\t")  # the selected attempt
        e.insert(3, "usable", "yes" if sel.status.iloc[0] == "usable" else "no")
        e.insert(4, "target", sel.target[sel.selected].iloc[0] if sel.selected.any() else "none")
        rows.append(e)
    pd.concat(rows).to_csv(out_root / "composition.tsv", sep="\t", index=False)
    log(f"{TISSUE}: {len(fits)} fits summarised")
    sys.exit()

# ==== reference sensitivity: the fits refitted and their references
# the parenchyma references are chosen on these; the other combined fits do not enter the choice
REF_FITS = (list(MAIN_GROUP_FITS) + ["Adams2020"]) if TISSUE == "parenchyma" else []
BLOOD_LINEAGE = {"Tcm/Naive helper T cells": "CD4 T", "Regulatory T cells": "CD4 T", "T cells": "CD4 T", "Cycling T cells": "CD4 T",
                 "Tcm/Naive cytotoxic T cells": "CD8 T", "Tem/Trm cytotoxic T cells": "CD8 T", "Tem/Temra cytotoxic T cells": "CD8 T",
                 "MAIT cells": "Unconventional T", "gamma-delta T cells": "Unconventional T", "CD16+ NK cells": "NK", "CD16- NK cells": "NK",
                 "Cycling NK cells": "NK", "Naive B cells": "B", "Memory B cells": "B", "Plasma cells": "B", "Classical monocytes": "Monocytes",
                 "Non-classical monocytes": "Monocytes", "DC2": "DCs", "pDC": "DCs", "HSC/MPP": "Progenitors",
                 "Megakaryocytes/platelets": "Megakaryocytes"}  # blood labels are not in the HLCA
N_REF = 6  # references in all, the main one included


def credible(f):
    return (out_root / f / "effects.tsv").exists() and (pd.read_csv(out_root / f / "effects.tsv", sep="\t").credible == "yes").any()


def comp_fits():  # every main or control vs control comparison with a credible effect in its main fit
    P = CMPS[CMPS.role.isin(["main", "source_effect"])]
    # the other combined fits (blood's venipuncture group, the parenchyma control comparison) are refitted when they have a
    # credible effect; they do not enter the choice of references (CHOICE_FITS)
    return [c for c in P.comparison if c not in REF_FITS and credible(c)] + [f for f in GROUP_FITS if f not in REF_FITS and credible(f)]


def choice_fits(comp):  # the fits the references are chosen on: parenchyma's REF_FITS; blood's comparisons (not its combined fit)
    return REF_FITS or [f for f in comp if f not in GROUP_FITS]


def refs_chosen():
    R = pd.read_csv(ref_root / "references.tsv", sep="\t")
    return list(R.cell_type[R.chosen == "yes"])


def absent_refs(fit, refs):  # references absent from 5% or more of the fit's donors (the main fit's cell counts)
    cc = pd.read_csv(out_root / fit / "cell_counts.tsv", sep="\t", index_col=0)
    return [r for r in refs if r not in cc or (cc[r] == 0).mean() >= 0.05]


def main_reference(fit):
    return pd.read_csv(out_root / fit / "fit.tsv", sep="\t").reference.iloc[0]


def ref_dir(fit, ref):
    return ref_root / fit / ref.replace(" ", "_").replace("/", "-")  # "/" in a blood label


if ARGS[:1] == ["--references"]:
    if TISSUE not in ("parenchyma", "blood"):
        sys.exit("10_composition.py --references: parenchyma or blood")
    MODE = ARGS[1] if len(ARGS) == 2 else ""
    COMP_FITS = comp_fits()
    if MODE == "list":
        for fit in COMP_FITS:
            for r in refs_chosen():
                if r != main_reference(fit) and r not in absent_refs(fit, [r]):
                    print(fit, r.replace(" ", "_"))
    elif MODE == "choose":
        ref_root.mkdir(parents=True, exist_ok=True)
        obs = sf.atlas_cells(run, TISSUE, de_cell_type)
        donors = comparison_donors()
        counts = pd.crosstab(obs.donor, obs.cell_type); prop = counts.div(counts.sum(1), axis=0)
        T = pd.DataFrame({"absent_tissue": (counts == 0).mean(), "dispersion": prop.var() / prop.mean()})
        for fit in choice_fits(COMP_FITS):  # blood: its comparisons with a credible effect (its combined fit does not enter the choice)
            cells = sf.fit_cells(obs, donors, GROUP_FITS.get(fit, [fit]))
            c = pd.crosstab(cells.donor, cells.cell_type).reindex(columns=T.index, fill_value=0)
            T[f"absent_{fit}"] = (c == 0).mean()
        H = pd.read_csv(HLCA_HIERARCHY, sep="\t", dtype=str).fillna("None")

        def lineage(x):
            if TISSUE == "blood":
                return BLOOD_LINEAGE.get(x, x)
            for c in ["ann_level_1", "ann_level_2", "ann_level_3", "ann_level_4", "ann_level_5", "ann_finest_level"]:
                r = H[H[c] == x]
                if len(r):
                    return r.ann_level_3.iloc[0] if r.ann_level_2.iloc[0] in ("Myeloid", "Lymphoid") else r.ann_level_2.iloc[0]
            return x
        T["lineage"] = [lineage(x) for x in T.index]
        ok = (T[[c for c in T.columns if c.startswith("absent_")]] < 0.05).all(axis=1)
        T = T.sort_values("dispersion"); T["rank"] = np.nan; T.loc[ok, "rank"] = np.arange(1, ok.sum() + 1)
        ref0 = main_reference(choice_fits(COMP_FITS)[0])
        assert T[ok].index[0] == ref0, (T[ok].index[0], ref0)   # pertpy's automatic choice is the main fits' reference
        chosen, seen = [], set()
        for ct in T[ok].index:
            if T.at[ct, "lineage"] not in seen:
                chosen.append(ct); seen.add(T.at[ct, "lineage"])
            if len(chosen) == N_REF:
                break
        T["chosen"] = np.where(T.index.isin(chosen), "yes", "no")
        T.rename_axis("cell_type").reset_index().to_csv(ref_root / "references.tsv", sep="\t", index=False)
        log("references: " + ", ".join(f"{c} ({T.at[c, 'lineage']}, dispersion {T.at[c, 'dispersion']:.3f})" for c in chosen))
    elif MODE == "summary":
        refs_all = refs_chosen(); rows, diags = [], []
        for fit in REF_FITS + COMP_FITS:
            ref0 = main_reference(fit)
            E = []; bad = []  # references whose refit is not usable are left out
            absent = absent_refs(fit, [r for r in refs_all if r != ref0]) if fit in COMP_FITS else []
            refs = [r for r in refs_all if r not in absent] + ([ref0] if ref0 not in refs_all else [])
            for ref in refs:
                d = out_root / fit if ref == ref0 else ref_dir(fit, ref)
                if not (d / "effects.tsv").exists():
                    sys.exit(f"missing fit: {fit} with {ref}")
                sel = pd.read_csv(d / "selection.tsv", sep="\t")
                if sel.status.iloc[0] != "usable":
                    bad.append(ref); g = pd.read_csv(d / "diagnostics.tsv", sep="\t").set_index("diagnostic").value
                    g["reference"] = ref; g["fit"] = fit; g["usable"] = "no"; diags.append(g); continue
                e = pd.read_csv(d / "effects.tsv", sep="\t"); e["reference"] = ref; E.append(e)
                g = pd.read_csv(d / "diagnostics.tsv", sep="\t").set_index("diagnostic").value; g["reference"] = ref; g["fit"] = fit
                g["usable"] = "yes"; g["target"] = sel.target[sel.selected].iloc[0]
                diags.append(g)
            E = pd.concat(E)
            for ct in E.cell_type.unique():
                y = E[(E.cell_type == ct) & (E.reference != ct)]; lfc = y["log2-fold change"]
                cr = y[y.credible == "yes"]; l0 = E[(E.cell_type == ct) & (E.reference == ref0)]["log2-fold change"]
                sign = "+" if len(cr) and (cr["log2-fold change"] > 0).all() else "-" if len(cr) and (cr["log2-fold change"] < 0).all() else ("mixed" if len(cr) else "")
                rows.append(dict(fit=fit, cell_type=ct, credible_with=f"{len(cr)}/{len(y)}", n_credible=len(cr), n_references=len(y),
                                 sign_credible=sign, log2FC_main=round(float(l0.iloc[0]), 4) if len(l0) else np.nan,
                                 credible_main="yes" if len(l0) and E[(E.cell_type == ct) & (E.reference == ref0)].credible.iloc[0] == "yes" else "no",
                                 log2FC_min=round(float(lfc.min()), 4), log2FC_max=round(float(lfc.max()), 4),
                                 all_references="yes" if len(cr) == len(y) and len(y) else "no",
                                 references_not_usable=", ".join(bad), references_absent=", ".join(absent)))
        pd.DataFrame(rows).to_csv(ref_root / "reference_sensitivity.tsv", sep="\t", index=False)
        pd.DataFrame(diags).to_csv(ref_root / "diagnostics.tsv", sep="\t", index=False)
        log(f"summary: {len(rows)} rows; credible with every reference: " +
            "; ".join(f"{r['fit']} {r['cell_type']}" for r in rows if r["all_references"] == "yes"))
    else:
        sys.exit("usage: 10_composition.py <tissue> --references choose|list|summary")
    sys.exit()

# ==== one refit with another reference
if len(ARGS) == 3 and ARGS[1] == "--reference":
    FIT, REFERENCE = ARGS[0], ARGS[2].replace("_", " ")
    assert FIT in REF_FITS + comp_fits() and REFERENCE in set(refs_chosen()), (FIT, REFERENCE)
    TARGET_ACCEPT, NUTS_KWARGS = target(f"{FIT}/{REFERENCE}", TARGET_ACCEPT_REFIT)
    cells = sf.fit_cells(sf.atlas_cells(run, TISSUE, de_cell_type), comparison_donors(), GROUP_FITS.get(FIT, [FIT]))
    terms = (["cohort"] if FIT in GROUP_FITS else []) + (["sex"] if cells.sex.nunique() > 1 else []) + [sf.COND]
    formula = " + ".join(terms)
    assert formula == pd.read_csv(out_root / FIT / "fit.tsv", sep="\t").formula.iloc[0]
    out = ref_dir(FIT, REFERENCE); out.mkdir(parents=True, exist_ok=True)
    log(f"{FIT}: reference {REFERENCE}, formula {formula}, target {TARGET_ACCEPT}")
    sccoda_model = pt.tl.Sccoda()
    _, params, credible, effects = sf.fit(sccoda_model, sf.load(sccoda_model, cells), formula, REFERENCE, NUTS_KWARGS)
    effects.to_csv(out / "effects.tsv", sep="\t")
    pd.DataFrame([{"fit": FIT, "formula": formula, "reference": REFERENCE, "fdr": sf.FDR, "threshold_prob": params["threshold_prob"],
                   "acceptance_rate": params["mcmc"]["acceptance_rate"], "target_accept_prob": TARGET_ACCEPT}]).to_csv(out / "fit.tsv", sep="\t", index=False)
    diag = sf.diagnostics(sccoda_model, params, FIT, TARGET_ACCEPT)
    diag.to_csv(out / "diagnostics.tsv", sep="\t")
    log(f"{FIT} with {REFERENCE}: divergences {diag.value['divergences']}; credible effects {(effects.credible == 'yes').sum()} of {len(effects)}")
    sys.exit()

# ==== one main fit
if len(ARGS) != 1 or ARGS[0] not in COMPS + list(GROUP_FITS):
    sys.exit(f"usage: 10_composition.py <tissue> <fit> [--reference <ref>] | --summary | --references choose|list|summary; "
             f"fits of {TISSUE}: {', '.join(COMPS + list(GROUP_FITS))}")
FIT = ARGS[0]
TARGET_ACCEPT, NUTS_KWARGS = target(f"{TISSUE}/{FIT}", TARGET_ACCEPT_FIT)

obs = sf.atlas_cells(run, TISSUE, de_cell_type, log)

# the tissue's reference cell type, pertpy's automatic choice on every donor of the tissue; the formula does not enter the
# choice
sccoda_model = pt.tl.Sccoda()


def automatic_reference(cells):  # pertpy's automatic choice for these cells
    d = sccoda_model.load(ad.AnnData(obs=cells), type="cell_level", generate_sample_level=True,
                          cell_type_identifier="cell_type", sample_identifier="donor", covariate_obs=["condition"])
    d = sccoda_model.prepare(d, modality_key="coda", formula=sf.COND, reference_cell_type="automatic")
    return d["coda"].uns["scCODA_params"]["reference_cell_type"]


tissue_reference = automatic_reference(obs)
cells = sf.fit_cells(obs, comparison_donors(), GROUP_FITS.get(FIT, [FIT]))
counts = pd.crosstab(cells.donor, cells.cell_type)  # the 5% absence rule in this fit
own_reference = automatic_reference(cells)  # this fit's own automatic choice, recorded
present = tissue_reference in counts and (counts[tissue_reference] == 0).mean() < 0.05
REFERENCE = tissue_reference if present else own_reference  # see header
rule = "tissue automatic choice" if present else f"own automatic choice ({tissue_reference} absent from 5% or more of its donors)"
terms = (["cohort"] if FIT in GROUP_FITS else []) + (["sex"] if cells.sex.nunique() > 1 else []) + [sf.COND]  # design of step 05 (sex dropped when one level); comparison in a combined fit
formula = " + ".join(terms)
out = out_root / FIT  # one folder per fit
fig_dir = out / "figures"
out.mkdir(parents=True, exist_ok=True)
donors = cells.drop_duplicates("donor")
log(f"{TISSUE} {FIT}: {len(cells)} cells, {(donors.condition == sf.CASE).sum()} COPD and {(donors.condition == sf.CONTROL).sum()} "
    f"control donors, {cells.cell_type.nunique()} cell types; formula {formula}; reference {REFERENCE} ({rule}; own "
    f"automatic choice {own_reference})")

sccoda_data = sf.load(sccoda_model, cells)

sccoda_model.plot_boxplots(
    sccoda_data,
    modality_key="coda",
    feature_name="condition",
    figsize=(12, 5),
    add_dots=True,
)
save_figure(fig_dir, "boxplots.png")

sccoda_model.plot_stacked_barplot(
    sccoda_data, modality_key="coda", feature_name="condition", figsize=(4, 2)
)
save_figure(fig_dir, "stacked_barplot.png")

# prepare, NUTS, set_fdr at 0.2, credible effects, effects with SD from the samples
sccoda_data, params, credible, effects = sf.fit(sccoda_model, sccoda_data, formula, REFERENCE, NUTS_KWARGS)
credible.to_frame("credible").to_csv(out / "credible_effects.tsv", sep="\t")
effects.to_csv(out / "effects.tsv", sep="\t")
pd.DataFrame([{
    "fit": FIT, "formula": formula, "reference": REFERENCE, "reference_rule": rule, "tissue_automatic_reference": tissue_reference,
    "own_automatic_reference": own_reference, "donors_copd": int((donors.condition == sf.CASE).sum()),
    "donors_control": int((donors.condition == sf.CONTROL).sum()), "cells": int(len(cells)), "cell_types": int(cells.cell_type.nunique()),
    "cohorts": int(cells.cohort.nunique()), "fdr": sf.FDR, "threshold_prob": params["threshold_prob"],
    "acceptance_rate": params["mcmc"]["acceptance_rate"], "target_accept_prob": TARGET_ACCEPT,
}]).to_csv(out / "fit.tsv", sep="\t", index=False)  # the fit's record
counts.to_csv(out / "cell_counts.tsv", sep="\t")  # cells per donor and cell type
sf.diagnostics(sccoda_model, params, FIT, TARGET_ACCEPT).to_csv(out / "diagnostics.tsv", sep="\t")
log(f"{TISSUE} {FIT}: threshold_prob {params['threshold_prob']:.3f}; acceptance rate {params['mcmc']['acceptance_rate']:.2f}; "
    f"credible effects at FDR {sf.FDR}: {(effects.credible == 'yes').sum()} of {len(effects)}")

if (effects.credible == "yes").any():  # pertpy's barplot draws only credible effects and fails on none
    sccoda_model.plot_effects_barplot(
        sccoda_data, modality_key="coda", covariates="condition"
    )
    save_figure(fig_dir, "effects_barplot.png")
log("done")

"""Paths, settings and cohort sheet of the pipeline (pipeline_py/). Per-library inputs are written by 00_inputs.py to
$PIPELINE_OUT/input/<cohort>/ (layout in its docstring)."""
import os
from pathlib import Path

import numpy as np
import pandas as pd

PIPELINE_DIR = Path(__file__).resolve().parents[1]   # config.py lives in pipeline_py/lib/
REPO = Path(os.environ.get("PROJECT_ROOT", PIPELINE_DIR.parent))
# outputs, by default inside the repository folder
DEV_ROOT = Path(os.environ.get("PIPELINE_OUT", REPO / "data" / "pipeline_py"))
INPUT_ROOT = DEV_ROOT / "input"
OUT_ROOT = DEV_ROOT / "py"
# the 10x Genomics GRCh38-2024-A Cell Ranger reference (set REF_DIR to its folder): every cohort's genes are mapped to it
REF_DIR = Path(os.environ.get("REF_DIR", DEV_ROOT / "reference" / "refdata-gex-GRCh38-2024-A"))
HGNC_FILE = REPO / "scripts" / "reference" / "hgnc_complete_set_2026-09-28.txt.gz"
COHORT_TABLE = REPO / "scripts" / "reference" / "ingest_cohorts.tsv"
ANALYSIS_SET = REPO / "results" / "analysis_set.tsv"
DATASETS = pd.read_csv(PIPELINE_DIR / "datasets.tsv", sep="\t", comment="#", dtype=str)

# scDblFinder's default expected doublet rate per 1,000 cells (dbr.per1k = 0.008), always passed explicitly
DBL_RATE_PER_1K = 0.008

# genes removed from the count matrix right after QC, the mitochondrial % computed first; ribosomal and sex-chromosome genes
# are kept. Globin chains by HGNC symbol: HBA1, HBA2, HBB, HBD, HBE1, HBG1, HBG2, HBM, HBQ1, HBZ
RED_CELL_GENES = ("HBA1", "HBA2", "HBB", "HBD", "HBE1", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ",
                  "SLC4A1", "ALAS2", "AHSP", "CA1")


def dataset_dir(ds, step):
    return OUT_ROOT / "datasets" / ds / step


def log(*a):
    import datetime
    print(datetime.datetime.now().strftime("[%Y-%m-%d %H:%M:%S]"), *a, flush=True)


def write_10x_h5(path, X, barcodes, gene_ids, gene_names):
    """Write a genes x cells matrix in the Cell Ranger HDF5 layout. X: cells x genes sparse."""
    import h5py
    import scipy.sparse as sp
    M = sp.csc_matrix(X.T)  # genes x cells, CSC = per-cell columns
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        g.create_dataset("data", data=M.data.astype(np.int32), compression="gzip")
        g.create_dataset("indices", data=M.indices.astype(np.int64), compression="gzip")
        g.create_dataset("indptr", data=M.indptr.astype(np.int64))
        g.create_dataset("shape", data=np.array(M.shape, dtype=np.int32))
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
        ft = g.create_group("features")
        ft.create_dataset("id", data=np.array(gene_ids, dtype="S"))
        ft.create_dataset("name", data=np.array(gene_names, dtype="S"))
        ft.create_dataset("feature_type", data=np.array(["Gene Expression"] * len(gene_ids), dtype="S"))
        ft.create_dataset("genome", data=np.array(["GRCh38"] * len(gene_ids), dtype="S"))
        ft.create_dataset("_all_tag_keys", data=np.array(["genome"], dtype="S"))


# curated markers of the CellTypist Pan Immune Atlas v2 low-hierarchy cell types, for the blood cohorts (step 02 keeps those
# outside the shared genes for step 03). A typo and a retired symbol are corrected when read. Lung tissues use the HLCA
# marker genes (hlca_markers() below)
MARKER_FIX = {"SCL40A1": "SLC40A1", "SEPP1": "SELENOP"}


HLCA_MARKERS = PIPELINE_DIR / "reference" / "41591_2023_2327_MOESM3_ESM.xlsx"  # HLCA Supplementary Table 6


def hlca_markers():
    """The HLCA marker genes (Sikkema et al. 2023, Supplementary Table 6), {cell type (ann_finest_level):
    [marker genes, compartment then coarse type then cell type, as in the table]}. Names absent from GRCh38-2024-A are
    mapped by an HGNC previous or alias symbol that names one approved gene present in the reference; names that cannot
    be placed are dropped and listed in the second return value."""
    t = pd.read_excel(HLCA_MARKERS, sheet_name="6 - marker genes", header=1, index_col=0)
    ref = set(pd.read_csv(DEV_ROOT / "reference" / "genes.tsv", sep="\t").gene_name)
    h = pd.read_csv(HGNC_FILE, sep="\t", dtype=str, quoting=3, low_memory=False)
    h = h[h.status == "Approved"]
    old = {}
    for col in ("prev_symbol", "alias_symbol"):
        d = h[["symbol", col]].dropna().assign(k=lambda x: x[col].str.replace('"', "", regex=False).str.split("|")).explode("k")
        d = d[d.symbol.isin(ref)].drop_duplicates(["k", "symbol"])
        for k, g in d.groupby("k"):
            if len(g) == 1:
                old.setdefault(k, g.symbol.iloc[0])
    m, dropped = {}, {}
    for c in sorted({c[:-len("_marker")] for c in t.columns if c.endswith("_marker")}):
        genes = []
        for g in t[f"{c}_marker"].dropna().astype(str):
            g2 = g if g in ref else old.get(g)
            if g2 is None:
                dropped[g] = c
            elif g2 not in genes:
                genes.append(g2)
        m[c] = genes
    return m, dropped


def curated_markers(tissue="blood"):
    """Return (markers table, {cell type: [marker genes]}) for a tissue: CellTypist for blood, the HLCA marker genes for the
    lung tissues."""
    if tissue != "blood":
        m, _ = hlca_markers()
        return pd.DataFrame({"cell_type": list(m), "markers": [", ".join(v) for v in m.values()]}), m
    t = pd.read_excel(PIPELINE_DIR / "reference" / "celltypist_v2_Basic_celltype_information.xlsx", sheet_name="Main")
    m = {r["Low-hierarchy cell types"]: [MARKER_FIX.get(g.strip(), g.strip()) for g in str(r["Curated markers"]).split(",")
                                         if g.strip()] for _, r in t.iterrows()}
    return t, m


# donor sex from expression: the four Y-chromosome genes of Staedtler et al. 2013 against XIST
SEX_Y_GENES = ("RPS4Y1", "EIF1AY", "DDX3Y", "KDM5D")
SEX_RECORD = {"m": "M", "male": "M", "f": "F", "female": "F"}


# cohorts whose libraries hold different gene lists; step 01 joins their libraries keeping every gene, with zeros where a
# library lacks it. Huang2022: BD Rhapsody 2.3 writes only the genes with at least one molecule in a library's matrix, so a
# gene absent from a library has no counts there and the outer join with zeros is exact. Every other cohort: the genes shared
# by its libraries
OUTER_JOIN_COHORTS = ("Huang2022",)

# deposits named only by gene names of an annotation of the GRCh38-2020-A era. Step 00 matches a name that is unique in
# GRCh38-2020-A to that gene's Ensembl ID when it is a 2024-A gene, before the symbol and HGNC routes, and applies the checked
# corrections of reference/GRCh38-2020-A_name_checks.tsv (README beside it)
NAME_2020A_COHORTS = ("Lv2026", "Villasenor2023")
GRCH38_2020A_FEATURES = PIPELINE_DIR / "reference" / "GRCh38-2020-A_features.tsv.gz"
NAME_2020A_CHECKS = PIPELINE_DIR / "reference" / "GRCh38-2020-A_name_checks.tsv"


# the CellTypist models of step 03, in $PIPELINE_OUT/reference/celltypist/data/models/; step 03 stops if a file's MD5 differs.
# Blood: Immune_All_Low and Immune_All_High (v2, 2022-07-16). Lung tissues: Human_Lung_Atlas (v2, 2023-05-17, trained on the
# HLCA core)
CELLTYPIST_MD5 = {"Immune_All_Low.pkl": "f0ecbcf5687f2dff6dc5a46cecc9dab5",
                  "Immune_All_High.pkl": "41b6e072ee369418b7a6b7f06909869f",
                  "Human_Lung_Atlas.pkl": "bb198782a612415e56f6565fa9401d21"}
CELLTYPIST_MODELS = {"blood": ("Immune_All_Low.pkl", "Immune_All_High.pkl"), "bal": ("Human_Lung_Atlas.pkl",),
                     "distal_airway": ("Human_Lung_Atlas.pkl",), "parenchyma": ("Human_Lung_Atlas.pkl",)}

# the HLCA cell-type hierarchy (ann_finest_level and levels 1-5; a missing level is the string "None"); the lung labels of
# step 03 use its names
HLCA_HIERARCHY = REPO / "data" / "references" / "hlca" / "hlca_hierarchy.tsv"


def hlca_hierarchy():
    """The HLCA hierarchy indexed by ann_finest_level, with de_cell_type = level 4, else level 3, else level 2."""
    h = pd.read_csv(HLCA_HIERARCHY, sep="\t", keep_default_na=False).set_index("ann_finest_level")
    h["de_cell_type"] = h.ann_level_4.where(h.ann_level_4 != "None", h.ann_level_3.where(h.ann_level_3 != "None", h.ann_level_2))
    return h


def hlca_de_cell_type(labels):
    """The DE cell type of manual lung labels. A finest-level name takes its de_cell_type; a name of HLCA
    levels 3-4 (a label kept above the DE level where subtypes do not separate) is its own DE cell type; anything else
    (unlabelled, or a level-2 name such as Myeloid given to a cluster that mixes level-3 types) is NaN."""
    h = hlca_hierarchy()
    coarse = {v for c in ("ann_level_3", "ann_level_4") for v in h[c] if v != "None"}  # level 2 left out
    s = pd.Series(labels)
    return s.map(h.de_cell_type).where(s.isin(h.index), s.where(s.isin(coarse)))


# blood labels left out of DE (platelets bound to other cells; megakaryocytes and platelets)
BLOOD_EXCLUDED_FROM_DE = ("Platelet complexes", "Megakaryocytes/platelets")
# blood labels that form no DE unit but are real cells, kept in step 04's scoring: cytotoxic T cells whose states (Tem/Trm,
# Tem/Temra) do not separate, so that "T cells" stays a helper-only unit
BLOOD_NO_DE_UNIT = ("Cytotoxic T cells",)

# donor age recorded outside step 00's donors.tsv, read by step 05's age check and its age sensitivity analysis
# (DE_DESIGN_AGE=1)
AGE_FILES = {"Adams2020": {"path": REPO / "data" / "COPD" / "Adams2020" / "meta" / "donor_clinical_paper.tsv",
                           "donor_column": "subject", "age_column": "age"}}  # Table S1 of the article

# Donors that leave the dataset at step 00, so that they enter no step:
#   Zhang2025: the seven donors that the authors grade GOLD 0 (FEV1/FVC >= 0.70: not COPD by the spirometric definition, and not
#     controls), and donor dnaz5 (S18, library GSM9102271), not in the authors' analysis and without a deposited matrix;
#   Kaur2026: donor IR_032 (library GSM9152846, the donor's only library), not consistent with a lung digest
REMOVED_DONORS = {"Zhang2025": ("ua37", "ua41", "ua44", "ua46", "ua58", "ua64", "ua70", "dnaz5"),
                  "Kaur2026": ("IR_032",)}

# the analysis is run per comparison, not per cohort. inputs/comparisons.tsv defines each comparison (cohort, tissue, group of
# comparisons sharing the same tissue sources, role), inputs/comparison_donors.tsv its donors by arm (case, control) with
# current smoking where linked to the donor. Arms are coded with the conditions of step 00 in steps 05 and 10 (case "copd",
# control "healthy"), also for comparisons between cases or between controls, where "healthy" is only the reference arm
COMPARISONS_FILE = PIPELINE_DIR / "inputs" / "comparisons.tsv"
COMPARISON_DONORS_FILE = PIPELINE_DIR / "inputs" / "comparison_donors.tsv"


def comparisons():
    return pd.read_csv(COMPARISONS_FILE, sep="\t", comment="#", dtype=str, keep_default_na=False)


def comparison_donors(comparison=None):
    d = pd.read_csv(COMPARISON_DONORS_FILE, sep="\t", comment="#", dtype=str, keep_default_na=False)
    return d if comparison is None else d[d.comparison == comparison]


def de_cell_type(tissue, labels):
    """The DE cell type of each manual label, NaN for cells that form no DE unit (unlabelled, a blood
    label excluded from DE or without a DE unit, or a lung label outside the HLCA such as "Aberrant basaloid"). Blood: the label itself."""
    s = pd.Series(labels)
    if tissue == "blood":
        return s.where(~s.isin(BLOOD_EXCLUDED_FROM_DE + BLOOD_NO_DE_UNIT))
    out = hlca_de_cell_type(s.values)
    out.index = s.index
    return out


def save_figure(fig_dir, name, fig=None):
    """A plot written to a file"""
    import matplotlib.pyplot as plt
    fig_dir.mkdir(parents=True, exist_ok=True)
    (fig or plt.gcf()).savefig(fig_dir / name, dpi=150, bbox_inches="tight")
    plt.close("all")

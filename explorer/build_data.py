"""Explorer data: writes explorer/data/, every file the page reads. Run after explorer/figure_meta.R. Each part rewrites only
its own files. No result is recomputed: values are copied from the step outputs.
Inputs (read only):
  $EXPLORER_TISSUES/<tissue>/02_integration/ (one folder per tissue):
    atlas.h5ad (obs dataset, condition; obsm X_umap; X = log1p of library-size-normalised counts, the tissue's shared genes),
    03_annotation/cells_manual_annotation.tsv.gz, 05_differential_expression/<comparison>/{de_all_cell_types,cell_types}.tsv,
    06_meta_analysis/<group>/meta.tsv.gz, 07_gene_sets/gsea.tsv.gz
  data/_parts/figure_meta.json (figure_meta.R): comparison columns and labels, composition states, colours
Cells: per tissue, the labelled cells (an empty manual label is left out), a subsample of 50,000 (all when fewer) drawn
  by strata of cell type x cohort x condition, min(size, 30) per stratum, the rest in proportion (largest remainder), numpy
  default_rng(42), without replacement.
Files (little-endian; .gz = gzip level 9, mtime 0):
  data/meta.json                         tissues, cell types, cohorts, conditions and colours, genes per tissue, comparisons
  data/<tissue>/cells.bin.gz             uint32 n | n x f32 UMAP_1 | n x f32 UMAP_2 | n x u8 cell type | n x u8 cohort | n x u8 condition
  data/<tissue>/genes_<k>.bin            the tissue's gene records one after another, in parts of at most 90 MB (no record
                                         split), gene i's record being the gzip of
                                         uint32 n | f32 vmax | n x u32 delta-encoded cell indices | n x u8 round(v / vmax * 255);
                                         the page reads one record with an HTTP range request
  data/<tissue>/genes.idx                (n genes + 1) x u64 offsets into the parts laid end to end: gene i is bytes offset[i] to
                                         offset[i+1] - 1, in the part p with parts[p] <= offset[i] < parts[p+1], at offset[i] - parts[p]
  data/<tissue>/genes.parts              (n parts + 1) x u64: each part's first offset, then the end
  data/<tissue>/de.json.gz               the tissue's differential expression, one row per gene and DE cell type tested in any
                                         of its columns: genes, cell_types, row_gene, row_ct (indices), and per column (index of
                                         meta.comparisons) row, a, p: the rows it has, its effect (log2FC; pooled Hedges' g for a
                                         meta-analysis, 3 decimals) and adjusted p (3 significant digits)
  data/composition.json.gz, gsea.json.gz   column arrays
  meta.json also holds comparison_donors (donors per comparison and arm), examples (the gene box's EXAMPLE_GENE and the gene set
  box's example), gene_symbols (HGNC symbols of genes named only by their Ensembl ID) and the cohort table of the home page:
  cohorts.tsv (accession, first author, year, DOI) and, from the atlas, the cohort's labelled cells and its donors in the
  contrast (in_contrast) per condition
Parts (python build_data.py <part>): expression [<tissue> ...] (cells and per-gene files, one tissue or all), results (de, gene
sets, composition), names (gene symbols), meta (meta.json from the parts' records in data/_parts/, run after any part).
"""
import datetime
import gzip
import json
import os
import shutil
import struct
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

TIS = Path(os.environ["EXPLORER_TISSUES"]); REPO = Path(os.environ["PROJECT_ROOT"])
PART_BYTES = 90_000_000   # gene records per genes_<k>.bin part (GitHub's limit is 100 MB per file)
DATASETS_DIR = Path(os.environ.get("EXPLORER_DATASETS", REPO / "data" / "pipeline_py" / "py" / "datasets"))   # step 01, per cohort
OUT = Path(__file__).resolve().parent / "data"; PARTS = OUT / "_parts"   # each part's own record, read when meta.json is assembled
N_CELLS, MIN_PER_STRATUM, SEED = 50_000, 30, 42
TISSUES = ["parenchyma", "distal_airway", "bal", "blood"]
# the example gene of the gene boxes
EXAMPLE_GENE = "STAT3"
CONDITIONS = {"copd": "COPD", "healthy": "Control", "emphysema_no_obstruction": "Emphysema without obstruction"}
M = json.loads((PARTS / "figure_meta.json").read_text())   # written by figure_meta.R


def log(*a):
    print(datetime.datetime.now().strftime("[%H:%M:%S]"), *a, flush=True)


def gz(b):
    return gzip.compress(b, compresslevel=9, mtime=0)


def write(path, data):
    p = OUT / path; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(data)


def jgz(obj):
    return gz(json.dumps(obj, allow_nan=False, separators=(",", ":")).encode())


def col(x):
    x = pd.Series(x)
    if x.dtype.kind == "f":
        return [None if np.isnan(v) else float(f"{v:.5g}") for v in x]
    if x.dtype.kind in "iu":
        return [int(v) for v in x]
    if x.dtype.kind == "b":
        return [bool(v) for v in x]
    return [None if v is None or (isinstance(v, float) and np.isnan(v)) else str(v) for v in x]


def record(name, obj):
    PARTS.mkdir(parents=True, exist_ok=True); (PARTS / name).write_text(json.dumps(obj, allow_nan=False, separators=(",", ":")))


def part_expression(t):
    """cells and expression of one tissue: <t>/cells.bin.gz, <t>/genes_<k>.bin and <t>/genes.idx;
    its record holds the tissue's entry of meta.json and its cohorts' counts for the home table"""
    import scipy.sparse as sp
    CT = pd.DataFrame(M["cell_types"]); COH = pd.DataFrame(M["cohorts"]).set_index("cohort")
    A = TIS / t / "02_integration"
    with h5py.File(A / "atlas.h5ad", "r") as f:
        obs = ad.io.read_elem(f["obs"])[["dataset", "condition", "donor_id", "in_contrast", "sample_id"]].astype(str)
        genes = ad.io.read_elem(f["var"]).index.to_numpy()
        umap = f["obsm/X_umap"][:]
    lab = pd.read_csv(A / "03_annotation" / "cells_manual_annotation.tsv.gz", sep="\t", index_col=0, keep_default_na=False)
    obs["cell_type"] = lab.manual_celltype_annotation.reindex(obs.index).fillna("").values
    keep = np.where(obs.cell_type != "")[0]
    a = obs.iloc[keep]
    cohort_rows = []
    for c, d in a.groupby("dataset"):
        dc = d[d.in_contrast == "True"].drop_duplicates("donor_id")
        cohort_rows.append({"cohort": c, "tissue": t, "cells": int(len(d)), "cases": int((dc.condition == "copd").sum()),
                            "controls": int((dc.condition == "healthy").sum())})
    cts = CT[CT.tissue_set == ("blood" if t == "blood" else "lung")].sort_values("number")
    cts = cts[cts.label.isin(set(a.cell_type))]
    cohorts = [c for c in M["cohort_order"] if c in set(a.dataset)]
    assert set(a.cell_type) <= set(cts.label) and set(a.condition) <= set(CONDITIONS), (t, set(a.cell_type) - set(cts.label), set(a.condition))
    strata = (a.cell_type + "|" + a.dataset + "|" + a.condition).to_numpy()
    rng = np.random.default_rng(SEED)
    names, inv, size = np.unique(strata, return_inverse=True, return_counts=True)
    target = min(N_CELLS, len(a))
    g = np.minimum(size, MIN_PER_STRATUM); rest = size - g
    share = (target - g.sum()) * rest / max(rest.sum(), 1)
    n = g + np.floor(share).astype(int)
    n[np.argsort(-(share - np.floor(share)))[:target - n.sum()]] += 1
    n = np.minimum(n, size)
    pick = np.concatenate([rng.choice(np.where(inv == i)[0], n[i], replace=False) for i in range(len(names))])
    rows = np.sort(keep[pick]); s = obs.iloc[rows]
    u = umap[rows].astype("<f4")
    codes = [pd.Categorical(s.cell_type, categories=list(cts.label)).codes, pd.Categorical(s.dataset, categories=cohorts).codes,
             pd.Categorical(s.condition, categories=list(CONDITIONS)).codes]
    assert all((c >= 0).all() for c in codes)
    write(f"{t}/cells.bin.gz", gz(struct.pack("<I", len(rows)) + u[:, 0].tobytes() + u[:, 1].tobytes()
                                  + b"".join(c.astype(np.uint8).tobytes() for c in codes)))
    with h5py.File(A / "atlas.h5ad", "r") as f:   # the subsample's rows of X (and of the counts, for the scale), read in blocks
        X, ip = f["X"], f["X"]["indptr"][:]
        Cn, ipc = f["layers/counts"], f["layers/counts"]["indptr"][:]
        parts, scale = [], []
        for i in range(0, len(obs), 100_000):
            j = min(i + 100_000, len(obs)); w = rows[(rows >= i) & (rows < j)] - i
            if len(w):
                b = sp.csr_matrix((X["data"][ip[i]:ip[j]], X["indices"][ip[i]:ip[j]], ip[i:j + 1] - ip[i]), shape=(j - i, len(genes)))[w]
                c = sp.csr_matrix((Cn["data"][ipc[i]:ipc[j]], Cn["indices"][ipc[i]:ipc[j]], ipc[i:j + 1] - ipc[i]), shape=(j - i, len(genes)))[w]
                parts.append(b)
                # each cell's normalisation factor: X = log1p(counts * s), so s = expm1(x) / count at any stored entry (the first)
                scale.append(np.expm1(b.data[b.indptr[:-1]]) / c.data[c.indptr[:-1]])
    Mx = sp.vstack(parts).tocsc(); scale = np.concatenate(scale)
    # the genes that DE tested in the tissue but the atlas does not hold (the atlas keeps the genes every cohort
    # measured; DE uses each cohort's own genes), from step 01's matrices of the subsample's cells, normalised with each cell's
    # own atlas factor (log1p(count * s)); a cohort that did not measure a gene is recorded per gene (gene_unmeasured), not zero
    extra, unmeasured = extra_genes(t, s, scale, genes, cohorts, Mx.tocsr())
    if extra is not None:
        genes = np.concatenate([genes, extra["genes"]]); Mx = sp.hstack([Mx, extra["matrix"]]).tocsc()
    # one gzip record per gene, in gene order, in parts genes_<k>.bin of at most PART_BYTES (GitHub refuses files over 100 MB),
    # no record split between parts; genes.idx: the records' offsets in the parts laid end to end; genes.parts:
    # each part's first offset and the end. Written to a temporary folder and moved in place when complete
    nz, off, starts = [], [0], [0]
    tmpd = OUT / t / "genes.tmp"; shutil.rmtree(tmpd, ignore_errors=True); tmpd.mkdir(parents=True)
    fb = open(tmpd / "genes_0.bin", "wb"); used = 0
    for k in range(len(genes)):
        lo, hi = Mx.indptr[k], Mx.indptr[k + 1]
        idx, val = Mx.indices[lo:hi].astype(np.int64), Mx.data[lo:hi]
        vmax = float(val.max()) if len(val) else 0.0
        q = np.zeros(len(val), np.uint8) if vmax == 0 else np.round(val / vmax * 255).astype(np.uint8)
        rec = gz(struct.pack("<If", len(idx), vmax) + np.diff(idx, prepend=0).astype("<u4").tobytes() + q.tobytes())
        if used and used + len(rec) > PART_BYTES:
            fb.close(); starts.append(off[-1]); fb = open(tmpd / f"genes_{len(starts) - 1}.bin", "wb"); used = 0
        fb.write(rec); used += len(rec); off.append(off[-1] + len(rec))
        nz.append(int(len(idx)))
    fb.close(); starts.append(off[-1])
    (tmpd / "genes.idx").write_bytes(np.asarray(off, dtype="<u8").tobytes())
    (tmpd / "genes.parts").write_bytes(np.asarray(starts, dtype="<u8").tobytes())
    for f in list((OUT / t).glob("genes_*.bin")) + [OUT / t / "genes.bin", OUT / t / "genes.idx", OUT / t / "genes.parts"]:
        f.unlink(missing_ok=True)
    for f in tmpd.iterdir():
        f.replace(OUT / t / f.name)
    tmpd.rmdir()
    entry = {"tissue": t, "label": dict(zip(M["tissues"]["tissue"], M["tissues"]["label"]))[t], "n_cells": int(len(rows)),
             "n_labelled": int(len(keep)), "cell_types": list(cts.label), "cell_type_colors": list(cts.colour),
             "cell_type_numbers": [int(x) for x in cts.number], "cohorts": [COH.label[c] for c in cohorts],
             "cohort_colors": [COH.colour[c] for c in cohorts], "genes": [str(x) for x in genes], "gene_nonzero_cells": nz,
             "gene_unmeasured": unmeasured}
    record(f"tissue_{t}.json", {"entry": entry, "cohort_rows": cohort_rows})
    log(f"{t}: {len(keep)} labelled cells, subsample {len(rows)}, {len(genes)} genes")


def extra_genes(t, s, scale, genes, cohorts, Mx):
    """every gene that a cohort of the tissue measured (step 01) and the atlas does not hold, as a subsample x gene matrix in
    the atlas's scale, and per gene (index in the tissue's gene list) the codes of the cohorts that did not measure it"""
    import scipy.sparse as sp
    have = set(map(str, genes)); want = []
    for c in cohorts:   # each cohort's genes (the same in all its samples), in the cohort's order
        f0 = sorted((DATASETS_DIR / c / "01_quality_control" / "samples").glob("*.h5ad"))[0]
        with h5py.File(f0, "r") as h:
            want += [g for g in ad.io.read_elem(h["var"]).index.astype(str) if g not in have]
            have.update(want)
    want = list(dict.fromkeys(want))
    if not want:
        return None, {}
    col = {g: k for k, g in enumerate(want)}
    ids = s.index.to_numpy(); coh = s.dataset.to_numpy(); smp = s.sample_id.astype(str).to_numpy()
    R_, C_, V_, measured, worst = [], [], [], {c: set() for c in cohorts}, {}   # one matrix built at the end
    for c in cohorts:
        for sm in np.unique(smp[coh == c]):
            w = np.where((coh == c) & (smp == sm))[0]
            with h5py.File(DATASETS_DIR / c / "01_quality_control" / "samples" / f"{sm}.h5ad", "r") as h:
                var = ad.io.read_elem(h["var"]).index.astype(str); oi = ad.io.read_elem(h["obs"]).index
                cols = [k for k, g in enumerate(var) if g in col]
                X = ad.io.read_elem(h["X"]).tocsr()
            r = oi.get_indexer([x.split(":", 1)[1] for x in ids[w]])
            assert (r >= 0).all(), (c, sm, "subsample cells missing from step 01")
            # guard: the atlas genes recomputed from these step 01 counts must equal the atlas's X (same files, same scale)
            ai = var.get_indexer(list(map(str, genes)))
            Xa = X[r][:, ai]; Xa.data = np.log1p(Xa.data * np.repeat(scale[w], np.diff(Xa.indptr)))
            worst[c] = max(worst.get(c, 0.0), float(abs(Xa - Mx[w]).max()) if len(w) else 0.0)
            m = X[r][:, cols].tocoo()
            measured[c].update(var[cols])
            cmap = np.array([col[g] for g in var[cols]], dtype=np.int64)
            R_.append(w[m.row]); C_.append(cmap[m.col]); V_.append(np.log1p(m.data * scale[w][m.row]).astype(np.float32))
            del X, Xa, m
    bad = {c: v for c, v in worst.items() if v > 1e-4}
    if bad:
        sys.exit(f"{t}: step 01 counts do not reproduce the atlas for {bad}: the datasets and the atlas come from different runs")
    log(f"{t}: atlas X reproduced from step 01 for every cohort (largest difference {max(worst.values()):.1e})")
    E = sp.csc_matrix((np.concatenate(V_), (np.concatenate(R_), np.concatenate(C_))), shape=(len(s), len(want)))
    code = {c: i for i, c in enumerate(cohorts)}
    un = {str(len(genes) + k): [code[c] for c in cohorts if g not in measured[c]] for k, g in enumerate(want)}
    un = {k: v for k, v in un.items() if v}
    log(f"{t}: {len(want)} genes measured by a cohort but not in the atlas added from step 01; {len(un)} of them not measured by every cohort")
    return {"genes": np.array(want, dtype=object), "matrix": E}, un


def part_results():
    """differential expression per tissue (<t>/de.json.gz), gene sets and composition, for the columns of the figures"""
    C = pd.DataFrame(M["comparisons"])
    de_genes = set(); DT = {}
    for t in TISSUES:
        cols = C[C.tissue == t]
        parts = []
        for ci, r in cols.iterrows():
            A = TIS / t / "02_integration"
            if r.kind == "comparison":
                d = pd.read_csv(A / "05_differential_expression" / r.id / "de_all_cell_types.tsv", sep="\t", usecols=["variable", "cell_type", "log_fc", "adj_p_value"])
                d = d.rename(columns={"variable": "gene", "log_fc": "a"})
            else:
                d = pd.read_csv(A / "06_meta_analysis" / r.id.removeprefix("meta_") / "meta.tsv.gz", sep="\t", usecols=["gene", "cell_type", "g", "adj_p_value"]).rename(columns={"g": "a"})
            parts.append(d.assign(column=int(ci)))
        D = pd.concat(parts)
        genes = sorted(D.gene.astype(str).unique()); cts = list(dict.fromkeys(D.cell_type))
        de_genes |= set(genes)
        keys = D[["gene", "cell_type"]].drop_duplicates().sort_values(["gene", "cell_type"]).reset_index(drop=True)
        rid = pd.Series(np.arange(len(keys)), index=pd.MultiIndex.from_frame(keys))
        D["row"] = rid.loc[pd.MultiIndex.from_frame(D[["gene", "cell_type"]])].values
        gi = {g: i for i, g in enumerate(genes)}; ci_ = {c: i for i, c in enumerate(cts)}
        out = {"genes": genes, "cell_types": cts, "row_gene": [gi[g] for g in keys.gene.astype(str)], "row_ct": [ci_[c] for c in keys.cell_type],
               "columns": {}}
        for ci, d in D.groupby("column"):
            d = d.sort_values("row")
            out["columns"][str(ci)] = {"row": [int(x) for x in d.row], "a": [None if pd.isna(x) else round(float(x), 3) for x in d.a],
                                       "p": [None if pd.isna(x) else float(f"{x:.3g}") for x in d.adj_p_value]}
        write(f"{t}/de.json.gz", jgz(out))
        DT[t] = D
        log(f"{t}: differential expression, {len(keys)} gene x cell type rows, {len(cols)} columns, {len(D)} values")
    gs = []
    for t in TISSUES:
        f = TIS / t / "02_integration" / "07_gene_sets" / "gsea.tsv.gz"
        if not f.exists():
            continue
        d = pd.read_csv(f, sep="\t")
        d["column"] = [C.index[(C.id == (u if ut == "comparison" else "meta_" + u)) & (C.tissue == t)].tolist() for ut, u in zip(d.unit_type, d.unit)]
        d = d[d.column.str.len() > 0]
        d["column"] = d.column.str[0]
        gs.append(d[["column", "cell_type", "set", "nes", "padj"]])
    gs = pd.concat(gs)
    write("gsea.json.gz", jgz({k: col(gs[k]) for k in gs.columns}))
    CP = pd.DataFrame(M["composition"])
    write("composition.json.gz", jgz({k: col(CP[k]) for k in CP.columns}))
    record("de_genes.json", sorted(de_genes))
    # example for the gene set box: in the explant vs organ donor meta-analysis, the gene set with the most cell types where it
    # is significant (adjusted p < 0.05) both in the meta-analysis and in at least one of that comparison's cohorts; ties
    # broken by the smallest adjusted p in the meta-analysis (the example gene is fixed: EXAMPLE_GENE)
    grp = "explant_vs_organ_donor"
    mi = int(C.index[(C.kind == "meta") & (C.group == grp)][0]); ci = set(C.index[(C.kind == "comparison") & (C.group == grp) & (C.panel == "A")])
    def pick(d, key, p):
        m = d[(d.column == mi) & (d[p] < 0.05)]
        both = set(map(tuple, d[d.column.isin(ci) & (d[p] < 0.05)][[key, "cell_type"]].values))
        m = m[[(k, c) in both for k, c in zip(m[key], m.cell_type)]]
        r = m.groupby(key).agg(n=("cell_type", "size"), best=(p, "min")).sort_values(["n", "best"], ascending=[False, True])
        return str(r.index[0]), int(r.n.iloc[0]), float(r.best.iloc[0])
    es, esn, esp = pick(gs, "set", "padj")
    record("examples.json", {"gene_set": es})
    log(f"example gene set {es} ({esn} cell types, smallest adjusted p {esp:.2g})")
    log(f"results: {len(gs)} gene set rows, {len(CP)} composition rows")


def part_names():
    """gene symbols for the genes GRCh38-2024-A names only by their Ensembl ID (its gene_name is the ID): the HGNC approved
    symbol of that ID (an ID held by one approved entry), unless the symbol names another
    2024-A gene; the page shows the symbol, the data keep the ID. Reads the gene lists of the expression and results parts."""
    HG = pd.read_csv(REPO / "pipeline_py" / "reference" / "hgnc_complete_set_2026-09-28.txt.gz", sep="\t", dtype=str, quoting=3, low_memory=False)
    HG = HG[(HG.status == "Approved") & HG.ensembl_gene_id.notna()]
    HG = HG[~HG.ensembl_gene_id.duplicated(keep=False)]
    taken = set(pd.read_csv(REPO / "data" / "pipeline_py" / "reference" / "genes.tsv", sep="\t").gene_name)
    shown = set(json.loads((PARTS / "de_genes.json").read_text()))
    for t in TISSUES:
        shown |= set(json.loads((PARTS / f"tissue_{t}.json").read_text())["entry"]["genes"])
    sym = {g: x for g, x in zip(HG.ensembl_gene_id, HG.symbol) if g in shown and x not in taken}
    record("gene_symbols.json", sym)
    log(f"names: HGNC symbols for {len(sym)} of {sum(g.startswith('ENSG') for g in shown)} genes shown by their Ensembl ID")


def part_meta():
    """meta.json, assembled from the parts' records (run after any part)"""
    COH = pd.DataFrame(M["cohorts"]).set_index("cohort")
    rec = {t: json.loads((PARTS / f"tissue_{t}.json").read_text()) for t in TISSUES}
    meta = {"built": datetime.date.today().isoformat(), "tissues": [rec[t]["entry"] for t in TISSUES], "conditions": list(CONDITIONS.values()),
            "condition_colors": [M["ramps"]["up"], M["ramps"]["down"], "#9E9E9E"], "comparisons": M["comparisons"],
            "composition_columns": M["composition_columns"], "ramps": M["ramps"], "gene_sets": M["gene_sets"], "nes_lim": M["nes_lim"],
            "gene_symbols": json.loads((PARTS / "gene_symbols.json").read_text()),
            "examples": {"gene": EXAMPLE_GENE, "gene_set": json.loads((PARTS / "examples.json").read_text())["gene_set"]}}
    # cohort table of the home page: pipeline_py/inputs/review/cohorts.tsv and the atlas counts of the expression part
    CO = pd.read_csv(REPO / "pipeline_py" / "inputs" / "review" / "cohorts.tsv", sep="\t", comment="#", dtype=str, keep_default_na=False).set_index("cohort")
    CR = pd.DataFrame([r for t in TISSUES for r in rec[t]["cohort_rows"]])
    order = [c for c in M["cohort_order"] if c in set(CR.cohort)]
    tl = dict(zip(M["tissues"]["tissue"], M["tissues"]["label"]))
    meta["cohort_table"] = [{"cohort": c, "label": COH.label[c], "tissue": tl[CR.tissue[CR.cohort == c].iloc[0]],
                             "accession": CO.accession[c], "first_author": CO.first_author[c], "year": CO.year[c], "doi": CO.doi[c],
                             "cells": int(CR.cells[CR.cohort == c].sum()), "cases": int(CR.cases[CR.cohort == c].sum()),
                             "controls": int(CR.controls[CR.cohort == c].sum())} for c in order]
    # donors per comparison, by arm (pipeline_py/inputs/comparison_donors.tsv): [case arm, control arm] for the home table
    CD = pd.read_csv(REPO / "pipeline_py" / "inputs" / "comparison_donors.tsv", sep="\t", comment="#", dtype=str)
    n = CD.groupby(["comparison", "arm"]).donor_id.nunique().unstack(fill_value=0)
    meta["comparison_donors"] = {c: [int(n.loc[c, "case"]), int(n.loc[c, "control"])] for c in pd.DataFrame(M["comparisons"]).query("kind == 'comparison'").id}
    (OUT / "meta.json").write_text(json.dumps(meta, allow_nan=False, separators=(",", ":")))
    log(f"meta: {len(meta['tissues'])} tissues, {len(meta['cohort_table'])} cohorts, {len(meta['gene_symbols'])} gene symbols")


if __name__ == "__main__":
    part = sys.argv[1]
    if part == "expression":
        for t in (sys.argv[2:] or TISSUES):
            part_expression(t)
    elif part == "results":
        part_results()
    elif part == "names":
        part_names()
    elif part == "meta":
        part_meta()
    else:
        sys.exit(f"unknown part {part}")

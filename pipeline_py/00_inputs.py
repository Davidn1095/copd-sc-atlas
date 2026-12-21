"""Step 00: each cohort's deposit -> one input layout per library, the same for deposited matrices and Cell Ranger outputs:
  input/<cohort>/libraries.tsv          library, filtered_h5, raw_h5, cells_tsv, n_called, n_called_source, n_labelled,
                                        n_donors
  input/<cohort>/<library>/filtered_feature_bc_matrix.h5   reference gene IDs (GRCh38-2024-A)
  input/<cohort>/<library>/cells.tsv    barcode, sample_id, donor_id (cells with a donor label)
  input/<cohort>/donors.tsv             donor_id, sample_id, condition, sex_reported, age, in_contrast, ...
  input/<cohort>/gene_map.tsv           deposited feature -> reference gene ID and how
  input/<cohort>/extra_genes.tsv        deposited genes with an Ensembl ID absent from GRCh38-2024-A, kept
  reference/genes.tsv                   GRCh38-2024-A genes: gene_id, gene_name (the name every step uses), ref_name (the
                                        reference's), name_source, chrom, start, end (read by steps 01 and 02)
One table-driven reader covers every format (10x, 10x_h5, dense, mtx, aggr, bd_mex, h5ad, seurat_rds). Its inputs are
pipeline_py/inputs/ingest_cohorts.tsv (how to read each deposit; its header documents every column) and each cohort's
tables in pipeline_py/inputs/meta/ (libraries, donors, conditions, joins, drop rows).
- Raw droplets are the DecontX background wherever they exist (raw_h5): Cell Ranger's raw matrix, or BD's unfiltered
  matrix (format bd_mex). A 'single' library must hold one donor (checked here).
- Each library keeps every reference gene its deposit has; the intersection is taken at step 02.
- Rustam2023: the pre-terminal region only. Donors outside the contrast are flagged (in_contrast), not removed, except in
  Jimenez2026, of which only the COPD donors and the SEO controls are written. The donors of config.REMOVED_DONORS are
  not written.
- donors.tsv carries the recorded sex and age.
Gene mapping: Ensembl ID (version stripped); for Lv2026 and Villasenor2023 then a name unique in GRCh38-2020-A to that
gene's Ensembl ID, with the checked corrections of reference/GRCh38-2020-A_name_checks.tsv; then a symbol that names
exactly one reference gene not otherwise matched; then the HGNC complete set (approved, previous or alias symbol, each only
when it names one approved gene) to its Ensembl ID, when that ID is a reference gene not otherwise matched. Deposited rows
reaching the same reference gene are summed. Counts must be non-negative integers.
Usage: python 00_inputs.py <cohort>
"""
import gzip
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from lib.config import (ANALYSIS_SET, COHORT_TABLE, DATASETS, DEV_ROOT, GRCH38_2020A_FEATURES, HGNC_FILE, INPUT_ROOT,
                        NAME_2020A_CHECKS, NAME_2020A_COHORTS, REF_DIR, REMOVED_DONORS, REPO, log, write_10x_h5)


# ============================== reference genes and gene mapping ==============================
def reference_genes():
    ids, names, chrom, start, end = [], [], [], [], []
    with gzip.open(REF_DIR / "genes" / "genes.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            ids.append(re.search(r'gene_id "([^"]+)"', p[8]).group(1))
            names.append(re.search(r'gene_name "([^"]+)"', p[8]).group(1))
            chrom.append(p[0]); start.append(int(p[3])); end.append(int(p[4]))  # chromosome and position, for steps 01 and 02
    return pd.DataFrame({"gene_id": ids, "gene_name": names, "chrom": chrom, "start": start, "end": end})


def gene_names(ref):  # one name per gene, by Ensembl ID, for every cohort
    """The name every step uses for each reference gene: the HGNC symbol of its Ensembl ID (approved entries of the HGNC complete
    set); where HGNC has none, the reference's name when the reference gives one; else the Ensembl ID. An ID that
    HGNC gives two approved symbols keeps the one the reference uses. A name that several IDs would share stays with the ID
    whose name is its HGNC symbol, and the others take their Ensembl ID (with no HGNC ID among them, all take their IDs).
    The reference's own name stays in ref_name (the deposits' symbols are matched to it, map_to_reference)"""
    h = pd.read_csv(HGNC_FILE, sep="\t", dtype=str, quoting=3, low_memory=False)
    h = h[(h.status == "Approved") & h.ensembl_gene_id.notna()]
    sym = h.groupby("ensembl_gene_id").symbol.agg(list)
    idv = ref.gene_id.str.split(".").str[0]
    name, source = [], []
    for i, r in zip(idv, ref.itertuples()):
        s = sym.get(i)
        if isinstance(s, list) and len(s) == 1:
            name.append(s[0]); source.append("hgnc")
        elif isinstance(s, list):
            if r.gene_name not in s:
                sys.exit(f"{r.gene_id}: HGNC gives {s} and the reference {r.gene_name}; decide its name")
            name.append(r.gene_name); source.append("hgnc, the reference's of two symbols")
        elif r.gene_name != r.gene_id:
            name.append(r.gene_name); source.append("reference")
        else:
            name.append(r.gene_id); source.append("ensembl_id")
    g = ref.rename(columns={"gene_name": "ref_name"}).assign(gene_name=name, name_source=source)
    shared = g.gene_name.duplicated(keep=False)
    for n, d in g[shared].groupby("gene_name"):
        keep = d.index[d.name_source.str.startswith("hgnc")]
        if len(keep) > 1:
            sys.exit(f"{n}: the HGNC symbol of more than one Ensembl ID ({list(d.gene_id)}); choose one")
        for k in d.index.difference(keep):
            g.loc[k, ["gene_name", "name_source"]] = [g.gene_id[k], "ensembl_id, its name shared with another gene"]
    assert not g.gene_name.duplicated().any()
    return g[["gene_id", "gene_name", "ref_name", "name_source", "chrom", "start", "end"]]


def hgnc_tables():  # the HGNC complete set
    h = pd.read_csv(HGNC_FILE, sep="\t", dtype=str, quoting=3, low_memory=False)
    h = h[h.status == "Approved"].copy()
    for c in ("prev_symbol", "alias_symbol"):
        h[c] = h[c].fillna("").str.replace('"', "", regex=False)
    approved = set(h.symbol)
    ens = h.dropna(subset=["ensembl_gene_id"])
    ens = ens[~ens.ensembl_gene_id.duplicated(keep=False)]
    sym2ens = pd.Series(ens.ensembl_gene_id.values, index=ens.symbol.values)

    def unique_keys(col):  # keys naming exactly one approved entry and not themselves an approved symbol
        d = h[["symbol", col]].assign(key=h[col].str.split("|")).explode("key")
        d = d[(d.key != "") & ~d.key.isin(approved)].drop_duplicates(["key", "symbol"])
        d = d[~d.key.duplicated(keep=False)]
        return pd.Series(d.symbol.values, index=d.key.values)

    return approved, sym2ens, unique_keys("prev_symbol"), unique_keys("alias_symbol")


def name_2020a_tables(ds):  # the GRCh38-2020-A name route and its checked corrections
    f = pd.read_csv(GRCH38_2020A_FEATURES, sep="\t", header=None, names=["gene_id", "gene_name", "type"], dtype=str)
    n = f.gene_name.value_counts()
    f = f[f.gene_name.map(n) == 1]
    c = pd.read_csv(NAME_2020A_CHECKS, sep="\t", dtype=str)
    c = c[c.cohort == ds]
    return pd.Series(f.gene_id.values, index=f.gene_name.values), c.set_index("deposited_name")[["verdict", "matched_gene_id"]]


def map_to_reference(dep_ids, dep_names, ref, hgnc, n2020=None):
    """Map deposited genes to GRCh38-2024-A. Return (n_kept x n_dep aggregation matrix, the reference genes kept,
    gene_map table). Routes in order: Ensembl ID, unique reference symbol, HGNC symbol.
    For the cohorts of NAME_2020A_COHORTS (n2020 given): after the Ensembl ID, a name unique in
    GRCh38-2020-A goes to that gene's ID when it is a 2024-A gene not otherwise matched; names checked as matched to a
    different gene or merged (NAME_2020A_CHECKS) are left out of the symbol and HGNC routes; a merged name is added to the
    gene it was merged into (summed with the other row)."""
    ref_idx = pd.Series(np.arange(len(ref)), index=ref.gene_id)
    target = pd.Series(dep_ids).str.replace(r"\.\d+$", "", regex=True).map(ref_idx)
    names = pd.Series(dep_names)
    cand20 = np.zeros(len(target), bool)
    blocked = np.zeros(len(target), bool)
    if n2020 is not None:
        f20, checks = n2020
        by20 = names.map(f20).map(ref_idx)
        cand20 = target.isna().values & by20.notna().values & ~by20.isin(target.dropna()).values
        d20 = by20.where(cand20).dropna().duplicated(keep=False)  # two names on one gene: neither is used
        cand20[d20.index[d20].values] = False
        target[cand20] = by20[cand20]
        blocked = names.map(checks.verdict).isin(["different gene", "merged"]).values
    miss = target.isna().values
    u = ref.gene_name.value_counts()
    uniq = ref[ref.gene_name.map(u) == 1]
    by_sym = pd.Series(dep_names).map(pd.Series(uniq.index.values, index=uniq.gene_name))
    cand = miss & by_sym.notna().values & ~by_sym.isin(target[~miss]).values & ~blocked
    cand &= ~by_sym.duplicated(keep=False).values  # two deposited symbols on one gene: neither is used
    target[cand] = by_sym[cand]
    # HGNC route for symbols still unmapped: approved, previous or alias symbol -> approved symbol -> Ensembl ID
    approved, sym2ens, prev, alias = hgnc
    how_h = np.where(names.isin(approved), "hgnc_approved",
                     np.where(names.isin(prev.index), "hgnc_previous", np.where(names.isin(alias.index), "hgnc_alias", "")))
    appr = names.where(names.isin(approved), names.map(prev).fillna(names.map(alias)))
    by_h = appr.map(sym2ens).map(ref_idx)
    cand_h = target.isna().values & by_h.notna().values & ~by_h.isin(target.dropna()).values & ~blocked
    dup = by_h.where(cand_h).dropna().duplicated(keep=False)  # two deposited symbols on one gene: neither is used
    cand_h[dup.index[dup].values] = False
    target[cand_h] = by_h[cand_h]
    merged = np.zeros(len(target), bool)
    if n2020 is not None:  # a merged name is summed into the gene it was merged into
        mg = names.map(checks.matched_gene_id.where(checks.verdict == "merged")).map(ref_idx)
        merged = target.isna().values & mg.notna().values
        target[merged] = mg[merged]
    ok = target.notna().values
    by = np.where(cand20, "grch38_2020a", np.where(merged, "merged_2020a",
                  np.where(cand, "symbol", np.where(cand_h, how_h, np.where(ok, "ensembl", "unmapped")))))
    kept = np.unique(target[ok].astype(int).values)  # reference order
    row = pd.Series(np.arange(len(kept)), index=kept)
    A = sp.csr_matrix((np.ones(ok.sum()), (row[target[ok].astype(int).values].values, np.where(ok)[0])),
                      shape=(len(kept), len(dep_ids)))
    gm = pd.DataFrame({"deposited_id": dep_ids, "deposited_name": dep_names, "mapped_by": by,
                       "gene_id": np.where(ok, ref.gene_id.values[target.fillna(0).astype(int)], "")})
    dup = gm.gene_id[(gm.gene_id != "") & gm.gene_id.duplicated(keep=False)]
    gm["summed"] = gm.gene_id.isin(dup)
    genes = ref.iloc[kept].reset_index(drop=True)
    # a deposited gene still unmapped whose deposited ID is an Ensembl gene ID absent from GRCh38-2024-A (another Ensembl
    # release) stays in the data, as its own gene: ID the deposited one (no version), name by extra_gene_names(); added after
    # the reference genes
    dep_id = pd.Series(dep_ids).astype(str).str.replace(r"\.\d+$", "", regex=True)
    ext = np.where(~ok & dep_id.str.match(r"^ENSG\d+$").values & ~dep_id.isin(ref.gene_id).values)[0]
    if len(ext):
        A = sp.vstack([A, sp.csr_matrix((np.ones(len(ext)), (np.arange(len(ext)), ext)), shape=(len(ext), len(dep_ids)))]).tocsr()
        genes = pd.concat([genes, pd.DataFrame({"gene_id": dep_id.values[ext], "gene_name": names.values[ext]})], ignore_index=True)
        mb, gi = np.array(gm.mapped_by, dtype=object), np.array(gm.gene_id, dtype=object)   # writable copies
        mb[ext] = "kept_outside_reference"; gi[ext] = dep_id.values[ext]
        gm["mapped_by"], gm["gene_id"] = mb, gi
    absent = ref[~ref.gene_id.isin(gm.gene_id)]  # recorded only; not written to the matrix
    gm = pd.concat([gm, pd.DataFrame({"deposited_id": "", "deposited_name": "", "mapped_by": "absent_from_deposit",
                                      "gene_id": absent.gene_id.values, "summed": False})])
    return A, genes, gm


def extra_gene_names(extra, names, hgnc_file=HGNC_FILE):
    """The names of the genes kept outside the reference (map_to_reference): the HGNC symbol of the Ensembl ID; else the
    deposited name when it is an approved HGNC symbol, or a previous or alias symbol of exactly one approved symbol (that
    symbol); else the deposited name when it is not an Ensembl ID; else the ID. Stops when a name is taken by another gene."""
    h = pd.read_csv(hgnc_file, sep="\t", dtype=str, quoting=3, low_memory=False)
    h = h[h.status == "Approved"]
    by_id = h.dropna(subset=["ensembl_gene_id"]).groupby("ensembl_gene_id").symbol.agg(list)
    approved = set(h.symbol)
    old = {}
    for col in ("prev_symbol", "alias_symbol"):
        d = h[["symbol", col]].dropna().assign(k=lambda x: x[col].str.replace('"', "", regex=False).str.split("|")).explode("k")
        for k, g in d.groupby("k"):
            if k not in approved and g.symbol.nunique() == 1:
                old.setdefault(k, g.symbol.iloc[0])
    out, src = [], []
    for i, n in zip(extra.gene_id, extra.gene_name):
        s = by_id.get(i)
        if isinstance(s, list) and len(s) == 1:
            out.append(s[0]); src.append("hgnc, outside the reference")
        elif n in approved:
            out.append(n); src.append("hgnc (deposited symbol), outside the reference")
        elif n in old:
            out.append(old[n]); src.append("hgnc (previous or alias of the deposited name), outside the reference")
        elif not re.match(r"^ENSG\d+", n):
            out.append(n); src.append("deposited name, outside the reference")
        else:
            out.append(i); src.append("ensembl_id, outside the reference")
    e = extra.assign(gene_name=out, name_source=src)
    clash = e[e.gene_name.isin(set(names.gene_name)) | e.gene_name.duplicated(keep=False)]
    if len(clash):
        sys.exit("names of genes kept outside the reference already taken: "
                 + "; ".join(f"{r.gene_id} {r.gene_name}" for r in clash.itertuples()))
    return e


def check_counts(ds, lib, X):
    """Deposited counts must be non-negative integers (raw UMI counts)."""
    d = X.data
    if d.size and (d.min() < 0 or not np.array_equal(d, np.round(d))):
        sys.exit(f"{ds} {lib}: counts are not non-negative integers")


# ============================== readers ==============================
# Each reader returns a list of parts: dict(lib, X = cells x genes CSR, barcodes, ids, names), and a per-cell table
# (index = cell name: <library>_<barcode> for per-library inputs, the deposit's name otherwise; .library; deposit columns)
def read_tab(path):  # curated tables as text, "#" lines comments, "NA" missing
    return pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False, na_values=["NA"], quoting=3)


def ge_rows(ft):
    return (ft[2] == "Gene Expression").values if ft.shape[1] >= 3 else np.ones(len(ft), bool)


def read_10x(path):  # a triplet folder, or a file prefix <prefix>barcodes.tsv.gz ...
    pre = str(path) + "/" if Path(path).is_dir() else str(path)
    X = scipy.io.mmread(pre + "matrix.mtx.gz").tocsr()  # genes x cells
    bc = pd.read_csv(pre + "barcodes.tsv.gz", header=None, sep="\t", dtype=str)[0].values
    ft = pd.read_csv(pre + "features.tsv.gz", header=None, sep="\t", dtype=str, quoting=3)
    g = ge_rows(ft)
    return X[g].T.tocsr(), bc, ft[0].values[g], ft[1].values[g]


def read_10x_h5(path):
    with h5py.File(path, "r") as f:
        if "matrix" in f:
            m = f["matrix"]
            ids, names = m["features/id"][:].astype(str), m["features/name"][:].astype(str)
            g = (m["features/feature_type"][:].astype(str) == "Gene Expression") if "feature_type" in m["features"] \
                else np.ones(len(ids), bool)
        else:  # Cell Ranger 2: <genome>/genes, gene_names
            m = f[sorted(f.keys())[0]]
            ids, names = m["genes"][:].astype(str), m["gene_names"][:].astype(str)
            g = np.ones(len(ids), bool)
        shape = tuple(m["shape"][:])
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape)  # genes x cells
        bc = m["barcodes"][:].astype(str)
    return X[g].T.tocsr(), bc, ids[g], names[g]


def read_mex_zip(path):  # one BD Rhapsody 2.3 MEX archive (matrix.mtx.gz, barcodes.tsv.gz,
    # features.tsv.gz at its root; features named by gene symbol)
    import io
    import zipfile
    with zipfile.ZipFile(path) as z:
        rd = lambda n: io.BytesIO(gzip.decompress(z.read(n)))  # noqa: E731
        X = scipy.io.mmread(rd("matrix.mtx.gz")).tocsr()  # genes x cells
        bc = pd.read_csv(rd("barcodes.tsv.gz"), header=None, dtype=str)[0].values
        ft = pd.read_csv(rd("features.tsv.gz"), header=None, sep="\t", dtype=str, quoting=3)
    g = ge_rows(ft)
    return X[g].T.tocsr(), bc, ft[0].values[g], ft[1].values[g]


def read_bd(path):  # BD's filtered matrix and, as DecontX background, its
    # unfiltered matrix, whose feature list is longer: its columns are put in the filtered matrix's feature order
    X, bc, ids, names = read_mex_zip(path)
    rawf = path.with_name(path.name.replace("_RSEC_MolsPerCell_MEX.zip", "_RSEC_MolsPerCell_Unfiltered_MEX.zip"))
    rX, rbc, rids, _ = read_mex_zip(rawf)
    pos = pd.Series(np.arange(len(rids)), index=rids)
    if pd.Index(rids).duplicated().any() or not pd.Index(ids).isin(pos.index).all():
        sys.exit(f"{path.name}: the unfiltered matrix's features do not cover the filtered matrix's")
    if not pd.Index(bc).isin(rbc).all():
        sys.exit(f"{path.name}: called cells missing from the unfiltered matrix")
    return X, bc, ids, names, rX[:, pos[ids].values].tocsr(), rbc


def read_dense(path):  # a gene x cell text table, first column genes, header = cell names; read in blocks of genes
    sep = "," if ".csv" in str(path) else "\t"
    blocks, genes, cells = [], [], None
    for ch in pd.read_csv(path, sep=sep, index_col=0, chunksize=500):  # 500 genes x all cells per dense block
        cells = ch.columns.astype(str).values if cells is None else cells
        genes.extend(ch.index.astype(str))
        blocks.append(sp.csr_matrix(ch.values))
    X = sp.vstack(blocks).T.tocsr()
    return X, cells, np.array(genes), np.array(genes)  # symbol-only deposit: ID = symbol


def read_mtx(raw, input_, o):  # one MatrixMarket matrix with GENES=<file>:<symbol column>, BARCODES=, CELLS=<file>:<col>
    gfile, gcol = o["GENES"].split(":")
    cfile, ccol = o["CELLS"].split(":")
    genes = pd.read_csv(raw / gfile, sep="\t", dtype=str)
    bc = pd.read_csv(raw / o["BARCODES"], header=None, dtype=str)[0].values
    md = pd.read_csv(raw / cfile, sep="\t", dtype=str)
    if len(set(bc)) != len(bc) or set(md[ccol]) != set(bc):
        sys.exit("mtx: barcodes are duplicated or differ from the cell table")
    md = md.set_index(ccol).loc[bc]
    log(f"mtx: {len(genes)} genes, {len(bc)} barcodes; reading {input_}")
    X = scipy.io.mmread(raw / input_).T.tocsr()
    ids = genes.iloc[:, 0].values if genes.columns[0] != gcol else genes[gcol].values
    return [dict(lib=None, X=X, barcodes=bc, ids=ids, names=genes[gcol].values)], md


def read_aggr(raw, files, libs, o):  # port of read_aggr(): one aggr raw matrix of BLOCK barcodes per GEM well
    B, pre = int(o["BLOCK"]), raw / o["SERIES"]
    bc = pd.read_csv(f"{pre}_barcodes.tsv.gz", header=None, dtype=str)[0].to_numpy(dtype=str)
    if len(bc) != len(libs) * B:
        sys.exit("aggr: barcodes are not GEM wells x BLOCK")
    blk = bc.reshape(len(libs), B)  # well k = rows k*B..(k+1)*B-1 (column-major in R: same blocks)
    core = np.char.rpartition(blk.astype(str), "-")[:, :, 0]
    for k in range(len(libs)):
        if not (np.char.rpartition(blk[k].astype(str), "-")[:, 2] == str(k + 1)).all() or (k and not (core[k] == core[0]).all()):
            sys.exit("aggr: GEM well suffixes or core barcode order differ")
    wl = pd.Series(np.arange(B), index=core[0])
    ft = pd.read_csv(f"{pre}_features.tsv.gz", header=None, sep="\t", dtype=str, quoting=3)
    M = scipy.io.mmread(f"{pre}_matrix.mtx.gz").tocsc()  # genes x barcodes
    umi = np.asarray(M.sum(axis=0)).ravel()
    called = []
    for f in files:
        x = pd.read_csv(f, header=None, dtype=str)[0].str.strip()
        x = x[x != ""].str.replace(r"-\d+$", "", regex=True)
        if not x.isin(wl.index).all() or x.duplicated().any():
            sys.exit(f"aggr: {Path(f).name}: called barcodes not in the whitelist or duplicated")
        called.append(x.to_numpy(dtype=str))
    idx = [wl[x].values for x in called]
    S = np.array([[umi[b * B + j].sum() for b in range(len(libs))] for j in idx])
    best = S.argmax(axis=1)
    srt = np.sort(S, axis=1)
    ratio = srt[:, -1] / np.maximum(srt[:, -2], 1)
    if len(set(best)) != len(best) or (ratio < 10).any():
        sys.exit("aggr: the sample -> GEM well assignment is not one-to-one with a >= 10x lead")
    g = ge_rows(ft)
    Mg = M[g]
    parts = []
    for i, lib in enumerate(libs):
        cols = best[i] * B + idx[i]
        # the GEM well's raw droplets (barcodes with counts) as the DecontX background
        well = best[i] * B + np.arange(B)
        well = well[umi[well] > 0]
        parts.append(dict(lib=lib, X=Mg[:, cols].T.tocsr(), barcodes=called[i], ids=ft[0].values[g],
                          names=ft[1].values[g], raw_X=Mg[:, well].T.tocsr(), raw_barcodes=core[0][well - best[i] * B]))
        log(f"  {lib}: {len(cols)} called barcodes in GEM well {best[i] + 1} (lead {ratio[i]:.1f}x); "
            f"{len(well)} raw barcodes with counts")
    return parts


def read_h5ad_raw(path):  # a CELLxGENE h5ad: raw counts in .raw.X, Ensembl IDs as var index, symbols in feature_name
    import anndata as ad
    a = ad.read_h5ad(path)
    r = a.raw.to_adata() if a.raw is not None else a
    names = r.var["feature_name"].astype(str).values if "feature_name" in r.var else r.var_names.values
    md = a.obs.copy()
    return [dict(lib=None, X=sp.csr_matrix(r.X), barcodes=a.obs_names.values, ids=r.var_names.values, names=names)], md


def read_seurat_rds(path, o):  # an authors' Seurat object: RNA counts and meta.data, through rpy2 (as read_seurat_rds())
    import rpy2.robjects as ro
    from rpy2.robjects import pandas2ri
    from rpy2.robjects.conversion import localconverter
    if "BYTES" in o and path.stat().st_size != int(o["BYTES"]):
        sys.exit(f"{path.name}: size differs from BYTES")
    ro.r(f"""
suppressPackageStartupMessages({{library(Seurat); library(Matrix)}})
src <- readRDS("{path}")
md <- src@meta.data
cnt <- tryCatch(LayerData(src, assay = "RNA", layer = "counts"), error = function(e) GetAssayData(src, assay = "RNA", slot = "counts"))
rm(src); invisible(gc())
stopifnot(!anyDuplicated(colnames(cnt)), nrow(md) == ncol(cnt))
if (!identical(rownames(md), colnames(cnt))) {{
  stopifnot(identical(rownames(md), as.character(seq_len(ncol(cnt)))),
            identical(sub("_.*$", "", colnames(cnt)), gsub("-", "", md$orig.ident)),
            isTRUE(all.equal(unname(Matrix::colSums(cnt)), md$nCount_RNA)),
            identical(unname(as.integer(Matrix::colSums(cnt > 0))), as.integer(md$nFeature_RNA)))
  rownames(md) <- colnames(cnt)
}}
cnt <- as(cnt, "CsparseMatrix")
md[] <- lapply(md, function(v) if (is.factor(v)) as.character(v) else v)
""")
    x, i, p = (np.array(ro.r(f"cnt@{s}")) for s in ("x", "i", "p"))
    dims = tuple(int(v) for v in ro.r("dim(cnt)"))
    genes, cells = np.array(ro.r("rownames(cnt)")), np.array(ro.r("colnames(cnt)"))
    with localconverter(ro.default_converter + pandas2ri.converter):
        md = ro.conversion.rpy2py(ro.r("md"))
    ro.r("rm(cnt, md); invisible(gc())")
    X = sp.csc_matrix((x, i, p), shape=dims).T.tocsr()
    return [dict(lib=None, X=X, barcodes=cells, ids=genes, names=genes)], md


def fill(tpl, tab):  # {column} fields of a template, filled from each row of a table
    out = []
    for _, r in tab.iterrows():
        s = tpl
        for f in re.findall(r"\{([^}]+)\}", tpl):
            if f not in tab.columns:
                sys.exit(f"template field {{{f}}} is not a column of the samples table")
            s = s.replace("{" + f + "}", str(r[f]))
        out.append(s)
    return out


def parse_opts(x):
    import shlex
    return dict(t.split("=", 1) for t in shlex.split(x)) if isinstance(x, str) and x.strip() else {}


def cell_col(cells, col):
    if col == ".prefix":
        return pd.Series(cells.index.str.split("_").str[0], index=cells.index)
    if col == ".cell":
        return pd.Series(cells.index, index=cells.index)
    if col not in cells.columns:
        sys.exit(f"no per-cell column {col}")
    return cells[col]


def join_cells(cells, tab, cellcol, tcols, alias=None, inner=False, what=""):  # left or inner join of a curated table onto the cells
    key = tab[tcols].astype(str).agg("_".join, axis=1)
    if key.duplicated().any():
        sys.exit(f"{what}: duplicated keys")
    v = cell_col(cells, cellcol).astype(str)
    i = v.map(pd.Series(np.arange(len(tab)), index=key.values))
    if i.isna().any() and not inner:
        sys.exit(f"{what}: {int(i.isna().sum())} cells whose {cellcol} is not in the table ({list(v[i.isna()].unique()[:5])})")
    add = [c for c in tab.columns if c != "drop"]
    if alias is None:
        add = [c for c in add if not (c in tcols and c in cells.columns)]
    out = add if alias is None else [f"{alias}.{c}" for c in add]
    clash = set(out) & set(cells.columns)
    if clash:
        sys.exit(f"{what}: column(s) already in the cells: {sorted(clash)}")
    ii = i.fillna(0).astype(int).values
    for c, o in zip(add, out):
        cells[o] = np.where(i.notna().values, tab[c].values[ii], None)
    rm = i.isna().to_numpy().copy()  # writable (pandas 3 returns read-only views)
    if "drop" in tab.columns:
        rm |= i.notna().values & tab["drop"].str.lower().isin(["yes", "true"]).values[ii]
    return cells, rm


def parse_join(tok):
    inner = tok.endswith("?")
    tok = tok.rstrip("?")
    alias, rest = tok.split("=", 1)
    path, on = rest.rsplit("@", 1)
    cellcol, tc = on.split("=", 1)
    return dict(alias=alias, path=path, cellcol=cellcol, tcols=tc.split("+"), inner=inner)


def build_obs(spec, cells, deposit_cols):  # as build_obs(): name[=source][:type]; a|b logical OR; * keeps deposit columns
    tok = spec.split()
    obs = pd.DataFrame(index=cells.index)
    if tok and tok[0] == "*":
        obs = cells[deposit_cols].copy()
        tok = tok[1:]
    for t in tok:
        typ = t.split(":", 1)[1] if ":" in t else ""
        t = t.split(":", 1)[0]
        name, src = (t.split("=", 1) + [None])[:2] if "=" in t else (t, t)
        if src == ".label" and ".label" not in cells.columns:  # positional author labels are not read here
            obs[name] = None
            continue
        if "|" in src:
            v = np.logical_or.reduce([cell_col(cells, s).astype(str).str.upper().isin(["TRUE", "1"]).values
                                      for s in src.split("|")])
        else:
            v = cell_col(cells, src).values
        v = pd.Series(v, index=obs.index)
        obs[name] = pd.to_numeric(v, errors="coerce").astype("Int64") if typ == "int" else \
            pd.to_numeric(v, errors="coerce") if typ == "num" else v.astype(str) if typ == "chr" else v.values
    return obs


def read_cohort(row):  # read, joins and removals, meta.data and checks
    o = parse_opts(row.options)
    raw = REPO / row.raw
    samples = read_tab(REPO / row.samples)
    key = samples.columns[0]
    per_lib = "{" in row.input
    if per_lib:
        keep = ~samples["drop"].str.lower().isin(["yes", "true"]) if "drop" in samples else pd.Series(True, index=samples.index)
        libs = samples[key][keep].tolist()
        files = [raw / f for f in fill(row.input, samples[keep])]
        if o.get("REQUIRE") == "VERIFIED" and not all((f.parent / "VERIFIED").exists() for f in files):
            sys.exit(f"{row.cohort}: a realigned library has no VERIFIED flag")
        if row.format == "aggr":
            parts = read_aggr(raw, files, libs, o)
        elif row.format == "bd_mex":  # BD Rhapsody 2.3 outputs
            parts = []
            for lib, f in zip(libs, files):
                X, bc, ids, names, rX, rbc = read_bd(f)
                parts.append(dict(lib=lib, X=X, barcodes=bc, ids=ids, names=names, path=f, raw_X=rX, raw_barcodes=rbc))
                log(f"  {lib}: {X.shape[0]} cells x {X.shape[1]} genes; {rX.shape[0]} unfiltered barcodes")
        else:
            rd = {"10x": read_10x, "10x_h5": read_10x_h5, "dense": read_dense}[row.format]
            parts = []
            for lib, f in zip(libs, files):
                X, bc, ids, names = rd(f)
                parts.append(dict(lib=lib, X=X, barcodes=bc, ids=ids, names=names, path=f))
                log(f"  {lib}: {X.shape[0]} cells x {X.shape[1]} genes")
        cells = pd.concat([pd.DataFrame({".library": P["lib"]}, index=[f"{P['lib']}_{b}" for b in P["barcodes"]])
                           for P in parts])
    else:
        path = raw / row.input
        if row.format == "dense":
            X, bc, ids, names = read_dense(path)
            parts, md = [dict(lib=None, X=X, barcodes=bc, ids=ids, names=names)], pd.DataFrame(index=bc)
        elif row.format == "mtx":
            parts, md = read_mtx(raw, row.input, o)
        elif row.format == "h5ad":
            parts, md = read_h5ad_raw(path)
        elif row.format == "seurat_rds":
            parts, md = read_seurat_rds(path, o)
        else:
            sys.exit(f"format {row.format} cannot be read from one file")
        md = md.copy()
        md.index = parts[0]["barcodes"]
        md.insert(0, ".library", None)
        cells = md
    deposit_cols = [c for c in cells.columns if c != ".library"]
    if cells.index.duplicated().any():
        sys.exit(f"{row.cohort}: duplicated cell names")
    joins = [dict(tab=samples, cellcol=".library" if per_lib else row.key, tcols=[key], alias=None, inner=False,
                  what=Path(row.samples).name)]
    for tok in (row.joins.split() if isinstance(row.joins, str) else []):
        j = parse_join(tok)
        joins.append(dict(tab=read_tab(REPO / j["path"]), cellcol=j["cellcol"], tcols=j["tcols"], alias=j["alias"],
                          inner=j["inner"], what=j["alias"]))
    for js in joins:  # cells removed by a join are gone before the next one
        cells, rm = join_cells(cells, js["tab"], js["cellcol"], js["tcols"], js["alias"], js["inner"], js["what"])
        if rm.any():
            log(f"removing {int(rm.sum())} of {len(cells)} cells ({js['what']}: {'not in the table, or ' if js['inner'] else ''}a drop row)")
            cells = cells[~rm].copy()
    for a in (o["AGREE"].split(",") if "AGREE" in o else []):
        x, y = a.split(":")
        if not (cell_col(cells, x).astype(str).values == cell_col(cells, y).astype(str).values).all():
            sys.exit(f"{row.cohort}: {x} and {y} disagree")
    obs = build_obs(row.obs, cells, deposit_cols)
    dd = obs[["donor_id", "condition"]].drop_duplicates()
    if obs.condition.isna().any() or dd.donor_id.duplicated().any():
        sys.exit(f"{row.cohort}: condition missing, or a donor in two conditions")
    for e in (row.expect.split() if isinstance(row.expect, str) else []):
        col, want = e.split(":", 1)
        n = obs[["donor_id", col]].drop_duplicates()[col].astype(str).value_counts()
        for w in want.split(","):
            k, v = w.rsplit("=", 1)
            if int(n.get(k, 0)) != int(v):
                sys.exit(f"{row.cohort}: expected {v} donors with {col} = {k}, found {n.get(k, 0)}")
    # the 10x library of each cell: the file it came from (per-library inputs), else the deposit's library column
    if per_lib:
        obs["library"] = cells[".library"].values
    elif "library_id" in obs:
        obs["library"] = obs["library_id"].astype(str)
    else:
        obs["library"] = obs["sample_id"].astype(str)
    return parts, obs, per_lib


# ============================== cohort-level settings ==============================
def contrast_rules(ds):  # EXCLUDE and TISSUE of the cohort's de_spec in pipeline_py/inputs/analysis_set.tsv
    a = pd.read_csv(ANALYSIS_SET, sep="\t", comment="#", dtype=str, keep_default_na=False)
    spec = a[(a.dataset == ds) & (a.disease == "COPD")].de_spec.iloc[0]
    o = dict(t.split("=", 1) for t in spec.split())
    excl = [tuple(x.split("=", 1)) for x in o.get("EXCLUDE", "").split(";") if x]
    return excl, o.get("TISSUE")


def select_cells(ds, obs):
    """Cells written by this step. Jimenez2026: only the COPD donors and the SEO controls. Rustam2023: only the
    region of the cohort's contrast (TISSUE=pre_terminal in pipeline_py/inputs/analysis_set.tsv), the cohort's distal airway.
    The donors of config.REMOVED_DONORS are not written."""
    keep = pd.Series(True, index=obs.index)
    if ds in REMOVED_DONORS:
        gone = obs.donor_id.astype(str).isin(REMOVED_DONORS[ds])
        if gone.groupby(obs.donor_id.astype(str)).any().sum() != len(REMOVED_DONORS[ds]):
            sys.exit(f"{ds}: not every donor of REMOVED_DONORS is in the deposit")
        keep &= ~gone
    if ds == "Jimenez2026":
        keep = (obs.condition == "copd") | ((obs.condition == "healthy") & (obs.healthy_arm == "SEO"))
    excl, tissue = contrast_rules(ds)
    if tissue:
        keep &= obs.tissue.astype(str) == tissue
    return keep


def deposit_library(o_part, P):
    """One-file deposits: the library of every deposited cell, also of cells the curated tables remove (n_called counts
    the deposited cells of each library). Removed cells take the library of the same deposit name prefix when the
    library is the cell-name prefix, else none."""
    lib = o_part.library.astype(object).values.copy()
    miss = pd.isna(lib)
    if miss.any():
        pre = pd.Series(np.asarray(P["barcodes"], dtype=str)).str.split("_").str[0].values
        known = set(o_part.library.dropna())
        lib[miss] = np.where(np.isin(pre[miss], list(known)), pre[miss], None)
    return lib


# ============================== main ==============================
if __name__ == "__main__":
    ds = sys.argv[1]
    cfg = read_tab(COHORT_TABLE).set_index("cohort")
    if ds not in cfg.index or ds not in set(DATASETS.dataset):
        sys.exit(f"{ds}: not a cohort of pipeline_py/datasets.tsv and pipeline_py/inputs/ingest_cohorts.tsv")
    row = cfg.loc[ds]
    row["cohort"] = ds
    mode = DATASETS.set_index("dataset").doublets[ds]
    ref = reference_genes()
    names = gene_names(ref)   # the names every step uses (gene_name) and the reference's own (ref_name)
    (DEV_ROOT / "reference").mkdir(parents=True, exist_ok=True)
    tmp = DEV_ROOT / "reference" / f"genes.tsv.{ds}.tmp"   # written whole, then moved in place: cohorts run in parallel
    names.to_csv(tmp, sep="\t", index=False); tmp.replace(DEV_ROOT / "reference" / "genes.tsv")
    log(f"gene names: " + ", ".join(f"{k} {v}" for k, v in names.name_source.value_counts().items()))
    hgnc = hgnc_tables()
    log(f"{ds}: format {row.format}, input {row.input}")
    parts, obs, per_lib = read_cohort(row)
    sel = select_cells(ds, obs)
    log(f"{ds}: {len(obs)} cells after the curated tables; {int(sel.sum())} written")
    out = INPUT_ROOT / ds
    out.mkdir(parents=True, exist_ok=True)
    realigned = row.format == "10x_h5" and row.input.startswith("realigned/")
    libs, gms, mapped = [], [], {}
    all_names, extras = names.set_index("gene_id").gene_name, []   # with the genes kept outside the reference
    for P in parts:
        names_of_part = (pd.Index([f"{P['lib']}_{b}" for b in P["barcodes"]]) if per_lib else pd.Index(P["barcodes"]))
        o_part = obs.reindex(names_of_part)  # cells removed by the curated tables are rows of NaN
        written = names_of_part.isin(obs.index[sel.values])  # in the curated tables and selected (select_cells)
        lib_deposit = (np.full(len(names_of_part), P["lib"], dtype=object) if per_lib else
                       deposit_library(o_part, P))  # the library of every deposited cell, for n_called
        lib_values = [P["lib"]] if per_lib else sorted(o_part.library.dropna().unique())
        fp = hash((tuple(P["ids"]), tuple(P["names"])))
        if fp not in mapped:  # one gene mapping per distinct deposited feature list
            mapped[fp] = map_to_reference(P["ids"], P["names"], ref, hgnc,
                                          name_2020a_tables(ds) if ds in NAME_2020A_COHORTS else None)
            gms.append(mapped[fp][2].assign(feature_list=len(mapped)))
        A, genes, gm = mapped[fp]
        ext = genes[~genes.gene_id.isin(all_names.index)]
        if len(ext):  # genes kept outside the reference, named and recorded once per cohort
            en = extra_gene_names(ext[["gene_id", "gene_name"]].reset_index(drop=True), names)
            extras.append(en); all_names = pd.concat([all_names, en.set_index("gene_id").gene_name])
        for lib in lib_values:
            in_lib = lib_deposit == lib
            lab = o_part[in_lib & written]
            cells = pd.DataFrame({"barcode": np.asarray(P["barcodes"])[in_lib & written],
                                  "sample_id": lab.sample_id.astype(str).values, "donor_id": lab.donor_id.astype(str).values})
            if not len(cells):
                continue
            if mode == "single" and cells.donor_id.nunique() != 1:
                sys.exit(f"{ds} {lib}: {cells.donor_id.nunique()} donors in a library marked 'single'")
            safe = re.sub(r"[^A-Za-z0-9_.-]", "_", str(lib))
            d = out / safe
            d.mkdir(parents=True, exist_ok=True)
            cells.to_csv(d / "cells.tsv", sep="\t", index=False)
            n_called = int(in_lib.sum())
            if realigned and np.array_equal(P["ids"], ref.gene_id.values):  # Cell Ranger output on the reference, used as is
                rawf = P["path"].parent / "raw_feature_bc_matrix.h5"
                libs.append({"library": safe, "filtered_h5": str(P["path"]), "raw_h5": str(rawf) if rawf.exists() else "",
                             "cells_tsv": str(d / "cells.tsv"), "n_called": n_called,
                             "n_called_source": "Cell Ranger 8.0.0 filtered matrix (realigned, GRCh38-2024-A)"})
            else:
                X = P["X"][np.where(in_lib)[0]]
                check_counts(ds, lib, X)
                Xm = (A @ X.T).T.tocsr()
                bc = np.asarray(P["barcodes"])[in_lib]
                if len(set(bc)) != len(bc):
                    sys.exit(f"{ds} {lib}: duplicated barcodes within the library")
                out_names = all_names.reindex(genes.gene_id).values
                write_10x_h5(d / "filtered_feature_bc_matrix.h5", Xm, bc, genes.gene_id.values, out_names)
                raw_h5 = ""
                if "raw_X" in P:  # raw droplets wherever the deposit has them
                    check_counts(ds, f"{lib} raw", P["raw_X"])
                    write_10x_h5(d / "raw_feature_bc_matrix.h5", (A @ P["raw_X"].T).T.tocsr(), P["raw_barcodes"],
                                 genes.gene_id.values, out_names)
                    raw_h5 = str(d / "raw_feature_bc_matrix.h5")
                libs.append({"library": safe, "filtered_h5": str(d / "filtered_feature_bc_matrix.h5"), "raw_h5": raw_h5,
                             "cells_tsv": str(d / "cells.tsv"), "n_called": n_called,
                             "n_called_source": "BD Rhapsody 2.3 RSEC filtered matrix (realigned, GRCh38-2024-A)"
                             if row.format == "bd_mex" else f"cells of the library in the deposit ({row.format})"})
            libs[-1].update(n_labelled=len(cells), n_donors=cells.donor_id.nunique())
            log(ds, safe, f"{n_called} deposited, {len(cells)} written, {cells.donor_id.nunique()} donor(s)")
    lt = pd.DataFrame(libs)
    lt.to_csv(out / "libraries.tsv", sep="\t", index=False)
    # donors.tsv: one row per donor and sample, the recorded sex and age, and whether the donor is in the contrast
    o = obs[sel]
    cols = ["donor_id", "sample_id", "condition"] + [c for c in ("sex", "age", "healthy_arm", "tissue") if c in o]
    donors = o[cols].astype(str).drop_duplicates().rename(columns={"sex": "sex_reported"})
    excl, _ = contrast_rules(ds)
    donors["in_contrast"] = donors.condition.isin(["copd", "healthy"])
    for c, v in excl:
        donors.loc[donors[c].astype(str) == v, "in_contrast"] = False
    donors.to_csv(out / "donors.tsv", sep="\t", index=False)
    gm = pd.concat(gms)
    gm.to_csv(out / "gene_map.tsv", sep="\t", index=False)
    # the cohort's genes kept outside the reference (step 01 names them from this table)
    ex = pd.concat(extras, ignore_index=True) if extras else pd.DataFrame(columns=["gene_id", "gene_name", "name_source"])
    ex[["gene_id", "gene_name", "name_source"]].to_csv(out / "extra_genes.tsv", sep="\t", index=False)
    if len(ex):
        log(f"{ds}: {len(ex)} deposited genes kept outside GRCh38-2024-A: " + ", ".join(ex.gene_name.head(12)) + ("..." if len(ex) > 12 else ""))
    k = gm[gm.feature_list == 1].mapped_by.value_counts()
    log(f"{ds}: {len(lt)} libraries, {lt.n_labelled.sum()} cells, {donors.donor_id.nunique()} donors "
        f"({int(donors.drop_duplicates('donor_id').in_contrast.sum())} in the contrast); feature lists {len(mapped)}; "
        f"first list: Ensembl {k.get('ensembl', 0)}, GRCh38-2020-A {k.get('grch38_2020a', 0)}, merged {k.get('merged_2020a', 0)}, "
        f"symbol {k.get('symbol', 0)}, HGNC "
        f"{k.get('hgnc_approved', 0) + k.get('hgnc_previous', 0) + k.get('hgnc_alias', 0)}, unmapped {k.get('unmapped', 0)}, "
        f"absent from the deposit {k.get('absent_from_deposit', 0)}")

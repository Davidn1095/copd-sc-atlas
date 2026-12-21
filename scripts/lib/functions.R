################################################################################
# functions.R -- the shared configuration and functions of the R scripts; every script of scripts/ sources it first.
# Sections: configuration (paths, thresholds, gene exclusions, HGNC harmonisation), utilities (logging, analysis set, h5ad
# reading, QC metrics, doublets, gene harmonisation).
################################################################################

################################################################################
# Configuration: paths, thresholds and gene exclusions. Thresholds are defined here once; scripts read them and
# never redefine them (each can be overridden by an environment variable of the same name).
################################################################################

# --- Suppress Rplots.pdf creation from stray implicit prints ---
if (!interactive()) pdf(NULL)

# --- Helper: read environment variable with typed default ---
get_env <- function(key, default = "") {
  val <- Sys.getenv(key, default)
  if (identical(val, "")) default else val
}

get_env_numeric <- function(key, default) {
  as.numeric(get_env(key, as.character(default)))
}

get_env_integer <- function(key, default) {
  as.integer(get_env(key, as.character(default)))
}

# --- Paths ---
# PROJECT_ROOT is the single workspace root. All inputs and outputs live under it.
PROJECT_ROOT <- get_env("PROJECT_ROOT", getwd())   # scripts run from the project root (apptainer exec from the project root)

# --- Library path ---
lib_path <- Sys.getenv("R_LIBS_USER", "")
if (lib_path != "" && dir.exists(lib_path)) {
  .libPaths(c(lib_path, .libPaths()))
}

# --- Per-cohort environment ---
# ACC_DIR = data/<COPD|cross>/<cohort> for the per-cohort functions
ACC_DIR    <- get_env("ACC_DIR", getwd())
ACCESSION  <- trimws(get_env("ACCESSION", basename(ACC_DIR)))

# --- Cell QC ---
MIN_FEATURES     <- get_env_integer("MIN_FEATURES", 200)
MAX_MT_PCT       <- get_env_numeric("MAX_MT_PCT", 30)
MAX_RIBO_PCT     <- get_env_numeric("MAX_RIBO_PCT", 60)
IQR_MULT         <- get_env_numeric("IQR_MULT", 1.5)
N_VARIABLE_FEATURES <- get_env_integer("N_VARIABLE_FEATURES", 2000)

# --- Doublets ---
# Jimenez2026 pools 6 disease + 2 healthy donors per 10x lane (CMO multiplexing). The authors' per-cell map (Zenodo
# 14851902), the only donor key since the GEO CMO rows are all zero, keeps only cells assigned to one donor:
# demultiplexed singlets, so a second doublet pass could only subtract singlets.
DOUBLETS_PREFILTERED <- c("Jimenez2026")

# --- Differential-expression inclusion thresholds ---
#   MIN_CELLS_PER_DONOR = 20   cells per pseudobulk unit (donor x condition x tissue x timepoint x cell type);
#                              smaller units are dropped before any test
#   MIN_DONORS          = 3    donors per condition, per cell type, for the cell type to be tested
#   MIN_CELLS           = 50   minimum total counts over the cell type's gene-filtered pseudobulk matrix (the name
#                              is the override key; it gates counts, not cells)
#   PADJ_THRESH         = 0.05 the DEG criterion: adjusted p < PADJ_THRESH, with no fold-change filter
PADJ_THRESH         <- get_env_numeric("PADJ_THRESH", 0.05)
MIN_DONORS          <- get_env_integer("MIN_DONORS", 3)
MIN_CELLS           <- get_env_integer("MIN_CELLS", 50)
MIN_CELLS_PER_DONOR <- get_env_integer("MIN_CELLS_PER_DONOR", 20)

# Genes excluded from every test, by exact rule (is_excluded_gene() below):
# - mitochondrial genes: the MT- prefix (technical / stress correlate)
# - ribosomal protein genes: the HGNC "L ribosomal proteins" (729) and "S ribosomal
#   proteins" (728) groups as HGNC lists them (hgnc_complete_set.txt).
#   Genes that merely share the RPL/RPS prefix, such as the RPS6KA kinases, are kept.
# - haemoglobin genes: the ten globin chains listed below (red-cell contamination).
#   HBEGF is not a haemoglobin gene and is kept.
# - Y-chromosome genes: the list below, every HGNC gene located on Y only,
#   and the Ensembl IDs and names of scripts/reference/chrY_genes_ensembl.tsv (excluded_genes_hgnc()); with XIST and
#   TSIX, because sex-chromosome genes follow the sex balance of the groups, not disease. Pseudoautosomal genes kept.
# - erythroid markers SLC4A1, ALAS2, AHSP, CA1: the red-cell contamination the haemoglobin genes miss.
# - dissociation-induced genes: the van den Brink et al. 2017 list (Nat Methods 14:935,
#   doi:10.1038/nmeth.4437, Supplementary Table 5, 140 mouse genes), its 154 human orthologs
#   from the MGI homology report and the older names of four of them, plus HSPA6, a
#   stress-inducible human HSP70 with no mouse ortholog. Provenance and mapping:
#   scripts/reference/dissociation_genes_vandenbrink2017.tsv.
EXCLUDED_RIBOSOMAL_GENES <- c(
  "FAU", "RPL10", "RPL10A", "RPL10L", "RPL11", "RPL12", "RPL13", "RPL13A", "RPL14",
  "RPL15", "RPL17", "RPL18", "RPL18A", "RPL19", "RPL21", "RPL22", "RPL22L1", "RPL23",
  "RPL23A", "RPL24", "RPL26", "RPL26L1", "RPL27", "RPL27A", "RPL28", "RPL29", "RPL3",
  "RPL30", "RPL31", "RPL32", "RPL34", "RPL35", "RPL35A", "RPL36", "RPL36A", "RPL36AL",
  "RPL37", "RPL37A", "RPL38", "RPL39", "RPL39L", "RPL3L", "RPL4", "RPL41", "RPL5",
  "RPL6", "RPL7", "RPL7A", "RPL7L1", "RPL8", "RPL9", "RPLP0", "RPLP1", "RPLP2", "RPS10",
  "RPS11", "RPS12", "RPS13", "RPS14", "RPS15", "RPS15A", "RPS16", "RPS17", "RPS18",
  "RPS19", "RPS2", "RPS20", "RPS21", "RPS23", "RPS24", "RPS25", "RPS26", "RPS27",
  "RPS27A", "RPS27L", "RPS28", "RPS29", "RPS3", "RPS3A", "RPS4X", "RPS4Y1", "RPS4Y2",
  "RPS5", "RPS6", "RPS7", "RPS8", "RPS9", "RPSA", "UBA52"
)
EXCLUDED_HAEMOGLOBIN_GENES <- c("HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBE1", "HBZ",
                                "HBM", "HBQ1")
EXCLUDED_Y_GENES <- c(
  "AC006040.1", "AC006157.1", "AC006328.4", "AC006386.1", "AC007244.1", "AC007359.1",
  "AC007359.6", "AC007876.1", "AC008175.1", "AC009491.1", "AC009491.2", "AC009494.2",
  "AC009977.1", "AC010084.1", "AC010086.3", "AC010722.1", "AC010723.1", "AC010737.1",
  "AC010889.1", "AC010889.2", "AC010891.1", "AC010891.2", "AC011297.1", "AC011751.1",
  "AC012005.3", "AC012005.4", "AC012078.2", "AC022486.1", "AC024236.1", "AC064829.1",
  "AC244213.1", "AMELY", "BPY2", "BPY2B", "BPY2C", "CDY1", "CDY1B", "CDY2A", "CDY2B",
  "CSPG4P1Y", "DAZ1", "DAZ2", "DAZ3", "DAZ4", "DDX3Y", "EIF1AY", "ENSG00000223517",
  "ENSG00000228379", "ENSG00000229308", "ENSG00000235059", "ENSG00000236951",
  "ENSG00000251510", "ENSG00000254488", "ENSG00000260197", "FAM197Y1", "FAM197Y2",
  "FAM197Y3", "FAM197Y5", "FAM197Y5P", "FAM197Y6", "FAM197Y7", "FAM197Y8", "FAM224A",
  "FAM224B", "FAM41AY1", "FAM41AY2", "HSFY1", "HSFY2", "KDM5D", "LINC00266-4P",
  "LINC00278", "LINC00279", "LINC00280", "NLGN4Y", "NLGN4Y-AS1", "PCDH11Y", "PRKY",
  "PRORY", "PRY", "PRY2", "PRYP3", "RBMY1A1", "RBMY1B", "RBMY1D", "RBMY1E", "RBMY1F",
  "RBMY1J", "RP11-122L9.1", "RP11-414C23.1", "RP11-424G14.1", "RP11-65G9.1", "RPS4Y1",
  "RPS4Y2", "SEPTIN14P23", "SLC9B1P1", "SRY", "TBL1Y", "TGIF2LY", "TMSB4Y", "TSPY1",
  "TSPY10", "TSPY2", "TSPY3", "TSPY4", "TSPY8", "TSPY9", "TSPY9P", "TTTY1", "TTTY10",
  "TTTY11", "TTTY12", "TTTY13", "TTTY14", "TTTY15", "TTTY16", "TTTY17A", "TTTY17B",
  "TTTY17C", "TTTY18", "TTTY19", "TTTY1B", "TTTY2", "TTTY20", "TTTY21", "TTTY21B",
  "TTTY22", "TTTY23", "TTTY23B", "TTTY2B", "TTTY3", "TTTY3B", "TTTY4", "TTTY4B",
  "TTTY4C", "TTTY5", "TTTY6", "TTTY6B", "TTTY7", "TTTY7B", "TTTY8", "TTTY8B", "TTTY9B",
  "USP9Y", "UTY", "VCY", "VCY1B", "ZFY", "ZFY-AS1"
)
EXCLUDED_DISSOCIATION_GENES <- c(
  "ACTG1", "ANKRD1", "ARID5A", "ATF3", "ATF4", "BAG3", "BHLHE40", "BRD2", "BTG1",
  "BTG2", "CCN1", "CCNL1", "CEBPB", "CEBPD", "CEBPG", "CSRNP1", "CXCL1", "CXCL2",
  "CXCL3", "CYR61", "DCN", "DDX3X", "DDX5", "DES", "DNAJA1", "DNAJB1", "DNAJB4",
  "DUSP1", "DUSP8", "EGR1", "EGR2", "EIF1", "EIF5", "ERF", "ERFE", "ERRFI1", "FAM132B",
  "FOS", "FOSB", "FOSL2", "GADD45A", "GADD45G", "GCC1", "GEM", "H3-3B", "H3-5", "H3F3B",
  "H3F3C", "HIPK3", "HSP90AA1", "HSP90AA4P", "HSP90AB1", "HSP90AB3P", "HSPA1A",
  "HSPA1B", "HSPA5", "HSPA6", "HSPA8", "HSPB1", "HSPE1", "HSPH1", "ID3", "IDI1", "IER2",
  "IER3", "IER5", "IFRD1", "IL6", "IRF1", "IRF8", "ITPKC", "JUN", "JUNB", "JUND",
  "KCNE4", "KLF2", "KLF4", "KLF6", "KLF9", "LITAF", "LMNA", "MAFF", "MAFK", "MCL1",
  "MIDN", "MIR22HG", "MT1A", "MT1B", "MT1E", "MT1F", "MT1G", "MT1H", "MT1L", "MT1M",
  "MT1X", "MT2A", "MYADM", "MYC", "MYD88", "NCKAP5L", "NCOA7", "NFKBIA", "NFKBIZ",
  "NOCT", "NOP58", "NPPC", "NR4A1", "ODC1", "OSGIN1", "OXNAD1", "PCF11", "PDE4B",
  "PER1", "PHLDA1", "PNP", "PNRC1", "PPP1CC", "PPP1R15A", "PXDC1", "RAP1B", "RAP1BL",
  "RASSF1", "RHOB", "RHOH", "RIPK1", "SAT1", "SBNO2", "SDC4", "SERPINE1", "SKIL",
  "SLC10A6", "SLC38A2", "SLC41A1", "SOCS3", "SQSTM1", "SRF", "SRSF5", "SRSF7", "STAT3",
  "TAGLN2", "TIPARP", "TNFAIP3", "TNFAIP6", "TPM3", "TPPP3", "TRA2A", "TRA2B", "TRIB1",
  "TUBB4B", "TUBB6", "UBC", "USP2", "WAC", "ZC3H12A", "ZFAND5", "ZFP36", "ZFP36L1",
  "ZFP36L2", "ZYX"
)
EXCLUDED_GENES <- unique(c(EXCLUDED_RIBOSOMAL_GENES, EXCLUDED_HAEMOGLOBIN_GENES,
                          EXCLUDED_Y_GENES, "XIST", "TSIX",
                          "SLC4A1", "ALAS2", "AHSP", "CA1",
                          EXCLUDED_DISSOCIATION_GENES))
is_excluded_gene <- function(genes) {
  genes <- as.character(genes)
  startsWith(genes, "MT-") | genes %in% EXCLUDED_GENES | genes %in% excluded_genes_hgnc()
}

# --- Gene symbol harmonisation (HGNC complete set) ---
# Deposits name some genes differently (RIGI/DDX58, ATP5F1E/ATP5E, SELENOF/SEP15), so gene names are mapped onto
# the HGNC complete set (scripts/reference/hgnc_complete_set_2026-09-28.README) before pseudobulk and scoring
# (harmonise_genes(), below). Symbols map by approved symbol, then by a previous symbol and then by an alias, each
# only when it points to exactly one approved symbol; anything else is left as it is. The same mapping is applied
# to the Hallmark gene sets and the exclusion lists above.
HGNC_FILE <- file.path(PROJECT_ROOT, "scripts", "reference", "hgnc_complete_set_2026-09-28.txt.gz")
.hgnc <- new.env(parent = emptyenv())
hgnc_table <- function() {
  if (is.null(.hgnc$approved)) {
    if (!file.exists(HGNC_FILE)) stop("HGNC reference not found: ", HGNC_FILE, call. = FALSE)
    h <- utils::read.delim(gzfile(HGNC_FILE), colClasses = "character", quote = "",
                           na.strings = "", comment.char = "")
    h <- h[h$status == "Approved", c("hgnc_id", "symbol", "prev_symbol", "alias_symbol",
                                      "ensembl_gene_id")]
    # multi-valued fields are quoted in the HGNC file ("H1FV|H1F0")
    for (col in c("prev_symbol", "alias_symbol")) h[[col]] <- gsub("\"", "", h[[col]], fixed = TRUE)
    # previous symbols and aliases that name exactly one approved entry and are not themselves
    # an approved symbol; ambiguous ones are left unmapped
    unique_keys <- function(col) {
      v <- strsplit(ifelse(is.na(h[[col]]), "", h[[col]]), "|", fixed = TRUE)
      d <- unique(data.frame(key = unlist(v), symbol = rep(h$symbol, lengths(v)),
                             stringsAsFactors = FALSE))
      d <- d[nzchar(d$key) & !d$key %in% h$symbol, ]
      n <- table(d$key)
      d <- d[d$key %in% names(n)[n == 1], ]
      stats::setNames(d$symbol, d$key)
    }
    ens <- h[!is.na(h$ensembl_gene_id), ]
    dup_ens <- ens$ensembl_gene_id[duplicated(ens$ensembl_gene_id)]
    ens <- ens[!ens$ensembl_gene_id %in% dup_ens, ]
    .hgnc$approved <- h$symbol
    .hgnc$ensembl  <- stats::setNames(ens$symbol, ens$ensembl_gene_id)
    .hgnc$previous <- unique_keys("prev_symbol")
    .hgnc$alias    <- unique_keys("alias_symbol")
  }
  .hgnc
}
# One row per input symbol: the approved HGNC symbol it maps to (NA if none) and how.
hgnc_map_symbols <- function(sym) {
  H <- hgnc_table()
  sym <- as.character(sym)
  target <- rep(NA_character_, length(sym)); how <- rep("unmapped", length(sym))
  i <- sym %in% H$approved;                       target[i] <- sym[i];               how[i] <- "approved"
  j <- is.na(target) & sym %in% names(H$previous); target[j] <- H$previous[sym[j]]; how[j] <- "previous"
  k <- is.na(target) & sym %in% names(H$alias);    target[k] <- H$alias[sym[k]];    how[k] <- "alias"
  data.frame(original = sym, target = unname(target), how = how, stringsAsFactors = FALSE)
}
# The HGNC symbol of each input, or the input itself where it does not map.
harmonise_symbols <- function(sym) {
  m <- hgnc_map_symbols(sym)
  ifelse(is.na(m$target), m$original, m$target)
}
# The exclusion lists above in the HGNC namespace, so that a gene stays excluded under the symbol it is harmonised
# to, with every chrY gene: HGNC genes located on Y only, and the Ensembl gene IDs and Y-only gene names of releases
# 84, 93, 98, 110 and 116 in scripts/reference/chrY_genes_ensembl.tsv (download.R), which catch deposit
# rows that are not HGNC symbols (e.g. TTTY16 as ENSG00000225520); pseudoautosomal genes, including the separate
# Y-copy IDs Ensembl gives them from release 110, are not in it. KDM5D-DT and TTTY16 by name.
EXCLUDED_Y_EXTRA <- c("KDM5D-DT", "TTTY16")
CHRY_FILE <- file.path(PROJECT_ROOT, "scripts", "reference", "chrY_genes_ensembl.tsv")
excluded_genes_hgnc <- function() {
  if (is.null(.hgnc$excluded)) {
    h <- utils::read.delim(gzfile(HGNC_FILE), colClasses = "character", quote = "",
                           na.strings = "", comment.char = "")
    h <- h[h$status == "Approved" & !is.na(h$location), ]
    y <- utils::read.delim(CHRY_FILE, colClasses = "character", comment.char = "#", na.strings = "")
    .hgnc$excluded <- unique(c(harmonise_symbols(EXCLUDED_GENES),
                               h$symbol[grepl("^Y", h$location) & !grepl("X", h$location)],
                               y$gene_id[y$kind == "gene_id"], y$gene_name[y$kind == "gene_name"],
                               EXCLUDED_Y_EXTRA))
  }
  .hgnc$excluded
}

# --- Contrast: the condition labels of COPD and control in every cohort ---
CASE_CONDITION    <- "copd"
CONTROL_CONDITION <- "healthy"

# --- Parallelisation ---
# Number of cores: the scheduler's CPUs per task, else N_CORES, else 1
N_CORES <- get_env_integer("N_CORES",
  as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
)
cat("Cores available:", N_CORES, "\n")

# Set up future plan for Seurat parallel operations (ScaleData, etc.)
if (N_CORES > 1 && requireNamespace("future", quietly = TRUE)) {
  future::plan("multicore", workers = N_CORES)
  options(future.globals.maxSize = 100 * 1024^3)  # 100 GB
}

# BiocParallel for the Bioconductor packages
if (N_CORES > 1 && requireNamespace("BiocParallel", quietly = TRUE)) {
  BiocParallel::register(BiocParallel::MulticoreParam(workers = N_CORES))
}

################################################################################
# Utilities: logging, names, Seurat layers, h5ad reading, the analysis set
################################################################################

# --- Logging ---

log_msg <- function(...) {
  msg <- paste0(...)
  cat(format(Sys.time(), "[%H:%M:%S] "), msg, "\n", sep = "")
}

# --- String utilities ---

sanitize_name <- function(x) {
  gsub("[^A-Za-z0-9]+", "_", x)
}

# --- Seurat v5 layer handling ---

safe_join_layers <- function(seu, assay = "RNA") {
  if (!assay %in% Seurat::Assays(seu)) return(seu)
  if (inherits(seu[[assay]], "Assay5")) {
    lyr <- SeuratObject::Layers(seu[[assay]])
    if (length(lyr) > 1) {
      log_msg("Joining ", length(lyr), " layers in assay ", assay)
      seu <- SeuratObject::JoinLayers(seu, assay = assay)
    }
  }
  seu
}

# --- AnnData / h5ad reading ---

#' The Python interpreter for reticulate/anndata: the container's virtual environment, which its RETICULATE_PYTHON
#' names (scripts/container/Dockerfile).
resolve_anndata_python <- function() {
  cur <- Sys.getenv("RETICULATE_PYTHON", "")
  if (cur == "" || !file.exists(cur))
    stop("RETICULATE_PYTHON is unset or missing ('", cur, "'): run the stage in the project container", call. = FALSE)
  invisible(cur)
}

#' Read an .h5ad via reticulate/anndata and return raw-ish counts + obs.
#'
#' Returns list(counts = <genes x cells dgCMatrix>, obs = <data.frame aligned to
#' counts columns>). Uses adata.raw.X when present (raw UMI counts) unless
#' use_raw = FALSE. Gene names come from var$feature_name when available (the
#' CELLxGENE convention), else var_names with optional Ensembl -> symbol mapping.
#'
#' NOTE: reticulate auto-converts the pandas obs DataFrame to an R data.frame on
#' attribute access, so `adata$obs$to_csv(...)` would call a non-function. We
#' take the converted data.frame directly.
read_h5ad_anndata <- function(h5, use_raw = TRUE, ensembl_to_symbol = TRUE) {
  resolve_anndata_python()
  ad <- reticulate::import("anndata")
  adata <- ad$read_h5ad(h5)
  log_msg("h5ad: ", adata$n_obs, " cells x ", adata$n_vars, " vars (main)")

  src <- if (use_raw && !is.null(adata$raw)) adata$raw else adata
  counts <- reticulate::py_to_r(src$X)          # cells x genes sparse
  counts <- Matrix::t(counts)                   # -> genes x cells
  counts <- methods::as(counts, "CsparseMatrix")

  # Gene symbols: prefer var$feature_name (CELLxGENE), else var_names + optional
  # Ensembl -> symbol conversion.
  var_df <- tryCatch(reticulate::py_to_r(src$var), error = function(e) NULL)
  if (!is.null(var_df) && "feature_name" %in% colnames(var_df)) {
    genes <- as.character(var_df$feature_name)
  } else {
    genes <- as.character(reticulate::py_to_r(src$var_names$tolist()))
    if (ensembl_to_symbol && mean(grepl("^ENSG[0-9]+", genes)) > 0.5 &&
        requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      log_msg("  Converting Ensembl IDs to gene symbols...")
      mapping <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
        keys = genes, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
      genes <- ifelse(is.na(mapping[genes]), genes, mapping[genes])
    }
  }
  rownames(counts) <- make.unique(as.character(genes))
  colnames(counts) <- as.character(reticulate::py_to_r(adata$obs_names$tolist()))

  # obs: take the reticulate-converted R data.frame directly (to_csv would fail).
  obs <- adata$obs
  if (inherits(obs, "python.builtin.object")) obs <- reticulate::py_to_r(obs)
  obs <- as.data.frame(obs, stringsAsFactors = FALSE)
  if (is.null(rownames(obs)) || anyNA(rownames(obs)) ||
      !all(colnames(counts) %in% rownames(obs))) {
    rownames(obs) <- as.character(reticulate::py_to_r(adata$obs_names$tolist()))
  }
  obs[] <- lapply(obs, function(col) if (is.factor(col)) as.character(col) else col)
  obs <- obs[colnames(counts), , drop = FALSE]

  log_msg("  parsed: ", nrow(counts), " genes x ", ncol(counts), " cells | nnz=",
          length(counts@x), " | obs cols=", ncol(obs))
  list(counts = counts, obs = obs)
}

# --- Analysis set -----------------------------------------------------------------
# results/analysis_set.tsv: one row per cohort, with the contrast specification in de_spec (TISSUE, EXCLUDE) and the
# replication flag in meta_status. read_analysis_set() returns the COPD rows with de_case / de_ctrl and de_dir, the name of the
# cohort's results folder.
# de_spec "KEY=VALUE KEY=VALUE" -> named character vector
parse_de_spec <- function(spec) {
  tok <- strsplit(trimws(spec), " +")[[1]]
  stats::setNames(sub("^[^=]*=", "", tok), sub("=.*$", "", tok))
}

# Rows (pseudobulk units or cell counts) of one cohort's contrast: TISSUE, EXCLUDE (col=value;..., NA kept), then case /
# control on condition -> column grp.
apply_de_spec <- function(m, row) {
  e <- parse_de_spec(row$de_spec)
  if (!is.na(e["TISSUE"]))    m <- m[tolower(m$tissue) == tolower(e[["TISSUE"]]), ]
  if (!is.na(e["EXCLUDE"])) for (rule in trimws(strsplit(e[["EXCLUDE"]], ";", fixed = TRUE)[[1]])) {
    kv <- trimws(strsplit(rule, "=", fixed = TRUE)[[1]])
    if (!kv[1] %in% colnames(m)) stop("EXCLUDE column '", kv[1], "' not in the table of ", row$dataset)
    m <- m[!(!is.na(m[[kv[1]]]) & tolower(m[[kv[1]]]) == tolower(kv[2])), ]
  }
  lev <- tolower(m$condition)
  m$grp <- ifelse(lev == row$de_case, "case", ifelse(lev == row$de_ctrl, "control", NA_character_))
  m[!is.na(m$grp), ]
}

read_analysis_set <- function(path = file.path(PROJECT_ROOT, "results", "analysis_set.tsv")) {
  a <- utils::read.delim(path, comment.char = "#", stringsAsFactors = FALSE, quote = "")
  stopifnot(all(c("dataset", "disease", "tissue", "de_spec", "meta_status") %in% colnames(a)))
  a <- a[a$disease == "COPD", ]
  a$de_case <- "copd"; a$de_ctrl <- "healthy"
  a$de_dir <- vapply(seq_len(nrow(a)), function(i) {
    e <- parse_de_spec(a$de_spec[i])
    tag <- tolower(a$dataset[i])
    tag <- c(Rustam2023 = "rustam", Villasenor2023 = "villasenor")[tag] %||% tag
    paste0("de_copd_vs_healthy", if (!is.na(e["TISSUE"])) paste0("_", sanitize_name(tolower(e[["TISSUE"]]))) else "",
           "_", sanitize_name(tag))
  }, "")
  a$compartment_key <- tolower(sub(" .*$", "", a$tissue))   # parenchyma | bronchial | bal | blood
  a$compartment_key[a$compartment_key == "distal"] <- "bronchial"
  a
}
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0 || is.na(x)) y else x
# The folder of a cohort under data/ (data/<COPD|cross>/<dataset>).
acc_dir <- function(ds) { d <- Sys.glob(file.path(PROJECT_ROOT, "data", "*", ds)); d[!grepl("/(excluded|references)/", d)][1] }
# --- Pseudobulk ---
# x: a labelled object (cell_type_pruned). Counts are summed per donor x condition x tissue x timepoint x cell type after
# the gene names are mapped onto the HGNC reference; units of fewer than MIN_CELLS_PER_DONOR cells are dropped.
# Per-donor covariates present in the object (CARRY) are carried onto both tables. Returns list(counts = pb_counts,
# meta = pb_meta, cell_counts = cells per donor x condition x tissue x timepoint x cell type before the floor, with
# unlabelled cells as "unassigned").
PB_CARRY <- c("smoke", "sex", "gold", "age", "control_quality", "healthy_arm", "age_stratum", "disease_status",
              "age_years", "smoking_status", "technology", "pool", "in_published_analysis", "procurement")
make_pseudobulk <- function(x, acc, acc_dir) {
  SeuratObject::DefaultAssay(x) <- "RNA"
  x <- safe_join_layers(x)
  if (!"donor_id" %in% colnames(x@meta.data) && "subject_id" %in% colnames(x@meta.data)) x$donor_id <- x$subject_id
  if (!"tissue" %in% colnames(x@meta.data)) x$tissue <- "unknown"
  if (!"timepoint" %in% colnames(x@meta.data)) x$timepoint <- "none"
  stopifnot(all(c("donor_id", "condition", "tissue", "timepoint", "cell_type_pruned") %in% colnames(x@meta.data)))
  cov_lut <- lapply(setNames(nm = intersect(PB_CARRY, colnames(x@meta.data))), function(cov)
    tapply(as.character(x@meta.data[[cov]]), as.character(x$donor_id),
           function(z) { z <- z[!is.na(z)]; if (length(z)) z[1] else NA_character_ }))
  carry <- function(df) { for (cov in names(cov_lut)) df[[cov]] <- unname(cov_lut[[cov]][df$donor_id]); df }
  cc_type <- as.character(x$cell_type_pruned); cc_type[is.na(cc_type)] <- "unassigned"
  cc <- as.data.frame(table(donor_id = as.character(x$donor_id), condition = as.character(x$condition),
                            tissue = as.character(x$tissue), timepoint = as.character(x$timepoint),
                            cell_type = cc_type), stringsAsFactors = FALSE)
  names(cc)[names(cc) == "Freq"] <- "n_cells"
  cc <- cc[cc$n_cells > 0, ]
  cc$dataset_id <- acc
  cc <- carry(cc)
  x <- subset(x, cells = rownames(x@meta.data)[!is.na(x@meta.data$cell_type_pruned)])
  x <- harmonise_genes(x, acc, acc_dir)
  x$pb_id <- paste(x$donor_id, x$condition, x$tissue, x$timepoint, x$cell_type_pruned, sep = "__")
  counts <- SeuratObject::LayerData(x, assay = "RNA", layer = "counts")
  pb <- factor(x$pb_id)
  M <- Matrix::sparse.model.matrix(~ 0 + pb)
  colnames(M) <- sub("^pb", "", colnames(M))
  pb_counts <- counts %*% M
  colnames(pb_counts) <- levels(pb)
  ncell <- as.integer(table(x$pb_id)[levels(pb)])
  keep_units <- ncell >= MIN_CELLS_PER_DONOR             # smaller units are near-pure Poisson noise
  cat("  per-donor cell floor >=", MIN_CELLS_PER_DONOR, ": keeping ", sum(keep_units), " of ", length(keep_units),
      " pseudobulk units (", round(100 * mean(keep_units)), "%)\n", sep = "")
  pb_counts <- pb_counts[, keep_units, drop = FALSE]
  ncell <- ncell[keep_units]
  parts <- do.call(rbind, strsplit(colnames(pb_counts), "__", fixed = TRUE))
  meta <- data.frame(pb_id = colnames(pb_counts), donor_id = parts[, 1], condition = parts[, 2], tissue = parts[, 3],
                     timepoint = parts[, 4], cell_type = parts[, 5], dataset_id = acc, n_cells = ncell,
                     stringsAsFactors = FALSE)
  list(counts = pb_counts, meta = carry(meta), cell_counts = cc)
}

# --- Donor-level differential expression ---
# One cohort's units: the pseudobulk counts and metadata of its contrast (de_spec TISSUE and EXCLUDE, apply_de_spec()),
# pb_id prefixed with the dataset.
de_units <- function(counts, m, row) {
  m$dataset_id <- row$dataset
  m <- apply_de_spec(m, row)
  if (!nrow(m)) stop("no units of either condition in ", row$dataset)
  m$pb_id <- paste0(row$dataset, ":", m$pb_id)
  colnames(counts) <- paste0(row$dataset, ":", colnames(counts))
  list(counts = counts[, m$pb_id, drop = FALSE], meta = m)
}
# --- Donor covariates and the design of a donor-level fit ---
# results/de_diagnostics/covariates/donors.tsv: age and sex of every donor of each cohort's contrast.
# Sex is the recorded sex unless no sex is recorded or XIST and chrY expression give the other sex.
COV_DONORS <- file.path(PROJECT_ROOT, "results", "de_diagnostics", "covariates", "donors.tsv")
MIN_COV_DF <- 1                                   # limma's moderated variance handles a small residual df
donor_covariates <- function(dataset) {
  d <- utils::read.delim(COV_DONORS, stringsAsFactors = FALSE, colClasses = c(donor_id = "character"))
  d <- d[d$dataset == dataset, ]
  if (!nrow(d)) stop("no donor covariates for ", dataset, " in ", COV_DONORS)
  data.frame(donor_id = d$donor_id, age = suppressWarnings(as.numeric(d$age)), sex = d$sex,
             chemistry = if ("chemistry" %in% names(d)) ifelse(is.na(d$chemistry), "", d$chemistry) else "", stringsAsFactors = FALSE)
}
# The design of one fit on units u (donor_id, grp), with donor covariates cv (donor_covariates()): ~ age + sex + grp
# when age and sex are known for every donor of the fit and vary, and at least MIN_COV_DF residual df remain; otherwise
# age is dropped, then sex (a sex that is constant or not known for every donor leaves ~ age + grp). Age is centred
# and scaled within the fit. 10x chemistry (donor_covariates()$chemistry) enters first when the fit's donors mix
# chemistries and it is estimable, both conditions present in at least one chemistry; it is dropped last. A chemistry
# fully confounded with condition is not added. chem = FALSE leaves it out (a paper's own design that did not adjust
# for it). Returns list(mm, design, covariates, df), or list(msg) when ~ grp is not full rank.
fit_design <- function(u, cv, chem = TRUE) {
  k <- match(as.character(u$donor_id), cv$donor_id)
  u$grp <- factor(u$grp, levels = c("control", "case"))
  u$age <- cv$age[k]; u$sex <- cv$sex[k]
  u$chemistry <- if (!is.null(cv$chemistry)) cv$chemistry[k] else ""
  build <- function(covs) {
    w <- u
    if ("age" %in% covs) w$age <- as.numeric(scale(w$age))
    if ("sex" %in% covs) w$sex <- factor(w$sex)
    if ("chemistry" %in% covs) w$chemistry <- factor(w$chemistry)
    mm <- stats::model.matrix(stats::reformulate(c(covs, "grp")), w)
    rk <- qr(mm)$rank
    if (rk < ncol(mm) || !"grpcase" %in% colnames(mm)) return(NULL)
    list(mm = mm, design = paste0("~", paste(c(covs, "grp"), collapse = " + ")), covariates = covs, df = nrow(mm) - rk)
  }
  varies <- function(v) !anyNA(v) && length(unique(v)) > 1
  age_ok <- varies(u$age); sex_ok <- varies(u$sex)
  ch <- u$chemistry; dn <- !duplicated(u$donor_id)
  chem_ok <- chem && !anyNA(ch) && all(nzchar(ch)) && length(unique(ch)) > 1 &&
    any(tapply(u$grp[dn], ch[dn], function(g) length(unique(g)) == 2))          # estimable: both conditions in one chemistry
  base <- if (chem_ok) "chemistry" else character(0)
  for (covs in list(if (age_ok && sex_ok) c(base, "age", "sex"), if (age_ok && !sex_ok) c(base, "age"), if (sex_ok) c(base, "sex"),
                    if (length(base)) base)) {
    if (is.null(covs)) next
    d <- build(covs)
    if (!is.null(d) && d$df >= MIN_COV_DF) return(d)
  }
  d <- build(character(0))
  if (is.null(d)) list(msg = "design not full rank") else d
}

# Share of a marker-gated subgroup within its parent label. Per unit, k cells pass the gate out of n parent cells; speckle's
# logit transform (getTransformedProps), limma lmFit in the design mm (one row per unit) and an ordinary t on the condition
# coefficient, since a single feature leaves nothing to moderate. Caller ensures at least one gated cell.
gate_test <- function(k, n, units, mm, grp) {
  cl <- rep(rep(c("gate", "rest"), length(k)), as.vector(rbind(k, n - k)))
  sm <- factor(rep(rep(units, each = 2), as.vector(rbind(k, n - k))), levels = units)
  pl <- speckle::getTransformedProps(clusters = cl, sample = sm, transform = "logit")
  fit <- limma::lmFit(pl$TransformedProps["gate", units, drop = FALSE], mm); j <- which(colnames(mm) == "grpcase")
  t <- fit$coefficients[1, j] / (fit$stdev.unscaled[1, j] * fit$sigma[1])
  pr <- pl$Proportions["gate", units]
  list(t = unname(t), P = unname(2 * stats::pt(-abs(t), fit$df.residual[1])),
       logFC = log2(mean(pr[grp == "case"]) / mean(pr[grp == "control"])),
       extra = sprintf("mean share of parent case %.4f v control %.4f", mean(pr[grp == "case"]), mean(pr[grp == "control"])))
}

# Marker gates: a positive token may list alternatives, "IGLC1|IGLC2|IGLC3|IGLC7+" (at least one of them >= 1 count);
# negative tokens are single genes (0 counts). gate_genes(): every gene a gate reads; gate_present(): the gate can be
# applied with these genes (each positive token has a gene present, every negative gene present); gate_pass(): cells
# passing, from a logical gene x cell matrix of counts >= 1.
gate_genes <- function(g) unique(c(unlist(strsplit(g$pos, "|", fixed = TRUE)), g$neg))
gate_present <- function(g, genes) all(vapply(g$pos, function(p) any(strsplit(p, "|", fixed = TRUE)[[1]] %in% genes), TRUE)) && all(g$neg %in% genes)
gate_pass <- function(m, g) {
  ok <- rep(TRUE, ncol(m))
  for (p in g$pos) { a <- intersect(strsplit(p, "|", fixed = TRUE)[[1]], rownames(m)); ok <- ok & colSums(m[a, , drop = FALSE]) > 0 }
  if (length(g$neg)) ok <- ok & colSums(m[g$neg, , drop = FALSE]) == 0
  ok
}

# Marker gates: test_id -> parent labels, positive and negative genes (features "GENE+;GENE-").
claim_gates <- function(ct) {
  d <- ct[ct$category == "d", ]
  setNames(lapply(seq_len(nrow(d)), function(i) {
    f <- trimws(strsplit(d$features[i], ";", fixed = TRUE)[[1]])
    list(labels = trimws(strsplit(d$our_labels[i], ";", fixed = TRUE)[[1]]),
         pos = sub("\\+$", "", f[endsWith(f, "+")]), neg = sub("-$", "", f[endsWith(f, "-")]))
  }), d$test_id)
}

# Per cell type, limma-voom: edgeR TMM, voomWithQualityWeights, lmFit, eBayes, moderated t for COPD v control, with the
# design of fit_design(). A cell type is tested with >= MIN_DONORS donors per group; genes with >= 10 counts in at
# least as many units as the smaller group; >= MIN_CELLS total counts. Genes in is_excluded_gene() stay in the table,
# flagged (excluded_gene), so that they can be tested; the discovery counts (n_tested, n_sig) leave them out. Returns, per cell type, the summary fields and the limma table.
de_cohort <- function(u, row, cores = N_CORES) {
  cv <- donor_covariates(row$dataset)
  m <- u$meta; counts <- u$counts
  fit_cell_type <- function(ct) {
    ct_meta <- m[m$cell_type == ct, ]
    n_case <- length(unique(ct_meta$donor_id[ct_meta$grp == "case"]))
    n_ctrl <- length(unique(ct_meta$donor_id[ct_meta$grp == "control"]))
    skip <- function(msg, status = "skipped") list(ct = ct, status = status, n_case = n_case, n_ctrl = n_ctrl,
                                                   datasets = row$dataset, msg = msg)
    if (n_case < MIN_DONORS || n_ctrl < MIN_DONORS) return(skip(paste0("too few donors (case: ", n_case, ", ctrl: ", n_ctrl, ")")))
    x <- as.matrix(counts[, ct_meta$pb_id, drop = FALSE]); storage.mode(x) <- "integer"
    x <- x[rowSums(x >= 10) >= min(table(ct_meta$grp)), , drop = FALSE]
    if (sum(x) < MIN_CELLS) return(skip("too few total counts"))
    d <- fit_design(ct_meta, cv)
    if (is.null(d$mm)) return(skip(d$msg))
    mm <- d$mm
    fit <- tryCatch({
      y <- edgeR::calcNormFactors(edgeR::DGEList(counts = x), method = "TMM")
      v <- limma::voomWithQualityWeights(y, mm, var.group = NULL)
      list(v = v, fit = limma::eBayes(limma::lmFit(v, mm)))
    }, error = function(e) list(error = conditionMessage(e)))
    if (!is.null(fit$error)) return(skip(fit$error, "error"))
    tt <- limma::topTable(fit$fit, coef = "grpcase", number = Inf, sort.by = "none")
    df <- data.frame(gene = rownames(tt), cell_type = ct, logFC = tt$logFC, AveExpr = tt$AveExpr,
                     t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val, B = tt$B, stringsAsFactors = FALSE)
    df$excluded_gene <- is_excluded_gene(df$gene)                       # kept in the table; discovery counts skip them
    df <- df[order(df$adj.P.Val, df$P.Value), ]
    w <- fit$v$targets$sample.weights
    sig <- df$adj.P.Val < PADJ_THRESH & !df$excluded_gene
    list(ct = ct, status = "done", n_case = n_case, n_ctrl = n_ctrl, datasets = row$dataset,
         design = d$design, residual_df = d$df, n_tested = sum(!df$excluded_gene), n_sig = sum(sig),
         n_up = sum(sig & df$logFC > 0), n_down = sum(sig & df$logFC < 0), n_units = ncol(x), n_genes_fit = nrow(x),
         quality_weights = sprintf("median %.3f [%.3f-%.3f]", median(w), min(w), max(w)), table = df)
  }
  res <- parallel::mclapply(sort(unique(m$cell_type)), fit_cell_type, mc.cores = cores)
  cols <- c("n_case", "n_ctrl", "datasets", "design", "residual_df", "n_tested", "n_sig", "n_up", "n_down", "n_units", "n_genes_fit", "quality_weights", "msg")
  summ <- do.call(rbind, lapply(res, function(r) {
    if (!is.list(r)) r <- list(ct = NA, status = "error", msg = as.character(r))
    out <- data.frame(cell_type = r$ct, status = r$status, stringsAsFactors = FALSE)
    for (k in cols) out[[k]] <- if (is.null(r[[k]])) NA else r[[k]]
    out }))
  list(summary = summ, results = res)
}

# The name under which a cohort's SingleR predictions are stored (data/references/hlca/singler_pred_<arm>.tsv).
singler_arm <- function(acc) {
  c(Rustam2023 = "copd_rustam", Villasenor2023 = "copd_villasenor", Jimenez2026 = "multi_gse248688")[acc] %||%
    paste0("copd_", tolower(acc))
}

################################################################################
# QC metrics, Hallmark gene sets and gene harmonisation
################################################################################

# --- IQR bounds of the cell QC ---

iqr_bounds <- function(v, mult = IQR_MULT) {
  q <- quantile(v, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE, type = 7)
  iqr <- q[2] - q[1]
  c(q1 = q[1], q3 = q[2], iqr = iqr, lo = q[1] - mult * iqr, hi = q[2] + mult * iqr)
}

# --- MSigDB Hallmark gene sets ---
# The 50 Hallmark sets of one pinned MSigDB release, read from a
# cache in msigdbr's long format (gs_collection, gs_name, db_gene_symbol, db_version).
# The release is pinned by the cache file name, msigdb.<release>.rds.
#
# If the cache is absent, the release's Hallmark GMT is downloaded from the Broad
# MSigDB release directory and saved to the same path, holding the Hallmark
# collection only, with a provenance sidecar (<name>.provenance.tsv). msigdbr is
# not used to fetch: it is not in the container, and the database release it
# serves depends on the msigdbr version, so it cannot guarantee the pinned one.
# A cache found without a sidecar was not built by this loader: its release is
# read from its contents, and its provenance is recorded as unknown.
# The project's cache: data/references/msigdb/, frozen with its MD5 (msigdb.2025.1.Hs.rds.md5) and provenance sidecar.
MSIGDB_RDS <- file.path(PROJECT_ROOT, "data", "references", "msigdb", "msigdb.2025.1.Hs.rds")
check_msigdb_md5 <- function(path = MSIGDB_RDS) {
  want <- sub("\\s.*$", "", readLines(paste0(path, ".md5"), n = 1L))
  if (!file.exists(path) || unname(tools::md5sum(path)) != want)
    stop("MSigDB cache missing or not the frozen file (MD5 ", want, "): ", path, call. = FALSE)
  invisible(path)
}
MSIGDB_HALLMARK_URL <- "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/%s/h.all.v%s.symbols.gmt"

load_msigdb_hallmark <- function(path) {
  release <- sub("^msigdb\\.(.+)\\.rds$", "\\1", basename(path))
  if (!grepl("^[0-9]{4}\\.[0-9]+\\.(Hs|Mm)$", release)) {
    stop("Cannot read an MSigDB release from the cache name ", basename(path),
         "; expected msigdb.<release>.rds, for example msigdb.2025.1.Hs.rds", call. = FALSE)
  }
  sidecar <- sub("\\.rds$", ".provenance.tsv", path)
  now <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  kv_lines <- function(fields) paste(names(fields), vapply(fields, as.character, ""), sep = "\t")

  if (file.exists(path)) {
    msig <- readRDS(path)
    need <- c("gs_collection", "gs_name", "db_gene_symbol")
    if (!all(need %in% colnames(msig))) {
      stop("MSigDB cache ", path, " lacks the column(s) ",
           paste(setdiff(need, colnames(msig)), collapse = ", "), call. = FALSE)
    }
    held <- if ("db_version" %in% colnames(msig)) paste(unique(msig$db_version), collapse = ",") else NA
    if (!is.na(held) && held != release) {
      stop("MSigDB cache ", path, " holds release ", held, " but its name pins ", release,
           "; rename or remove it", call. = FALSE)
    }
    if (file.exists(sidecar)) {
      kv <- utils::read.delim(sidecar, header = FALSE, col.names = c("key", "value"),
                              colClasses = "character", quote = "")
      prov <- as.list(stats::setNames(kv$value, kv$key))
      log_msg("MSigDB ", prov$msigdb_release, " cache ", path, ": ", prov$provenance,
              if (!is.null(prov$fetched)) paste0(", fetched ", prov$fetched) else "")
    } else {
      prov <- list(
        msigdb_release = if (is.na(held)) "unrecorded in the cache" else held,
        provenance     = paste("UNKNOWN: this cache predates the loader and was not built by the",
                               "pipeline; the tool, version and date of its download were not recorded"),
        file_modified  = format(file.mtime(path), "%Y-%m-%d %H:%M:%S %Z"),
        rows           = nrow(msig),
        collections    = paste(sort(unique(msig$gs_collection)), collapse = ","),
        recorded       = now)
      written <- tryCatch({ writeLines(kv_lines(prov), sidecar); TRUE }, error = function(e) FALSE)
      log_msg("MSigDB cache ", path, ": provenance UNKNOWN (not built by this pipeline). Release ",
              prov$msigdb_release, ", read from its contents. ",
              if (written) paste0("Recorded in ", sidecar) else paste0("Could not write ", sidecar))
    }
  } else {
    url <- sprintf(MSIGDB_HALLMARK_URL, release, release)
    log_msg("MSigDB cache not found at ", path, "; downloading the ", release,
            " Hallmark sets from ", url)
    gmt <- tempfile(fileext = ".gmt")
    err <- tryCatch({ utils::download.file(url, gmt, mode = "wb", quiet = TRUE); NULL },
                    error = function(e) conditionMessage(e),
                    warning = function(w) conditionMessage(w))
    if (!is.null(err) || !file.exists(gmt) || file.size(gmt) == 0) {
      stop("Could not download the MSigDB ", release, " Hallmark gene sets from ", url,
           ", so the cache at ", path, " could not be built. The download needs internet ",
           "access; run once on a machine that has it. Underlying error: ",
           if (is.null(err)) "empty download" else err, call. = FALSE)
    }
    parts <- strsplit(readLines(gmt, warn = FALSE), "\t", fixed = TRUE)
    if (length(parts) != 50L || !all(startsWith(vapply(parts, `[`, "", 1), "HALLMARK_"))) {
      stop("The file downloaded from ", url, " does not hold the 50 Hallmark sets; ",
           "nothing was saved to ", path, call. = FALSE)
    }
    msig <- do.call(rbind, lapply(parts, function(p) data.frame(
      gs_collection = "H", gs_name = p[1], db_gene_symbol = unique(p[-(1:2)]),
      db_version = release, stringsAsFactors = FALSE)))
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(path, ".tmp")
    saved <- tryCatch({ saveRDS(msig, tmp); file.rename(tmp, path) }, error = function(e) FALSE)
    if (!isTRUE(saved)) {
      unlink(tmp)
      stop("Downloaded the MSigDB ", release, " Hallmark sets but could not save them to ", path,
           "; check that the directory is writable.", call. = FALSE)
    }
    prov <- list(
      msigdb_release = release,
      provenance     = "downloaded by load_msigdb_hallmark() in functions.R (Hallmark collection only)",
      source         = url,
      gmt_md5        = unname(tools::md5sum(gmt)),
      fetched        = now,
      sets           = length(parts),
      genes          = length(unique(msig$db_gene_symbol)),
      R              = paste(R.version$major, R.version$minor, sep = "."),
      recorded       = now)
    writeLines(kv_lines(prov), sidecar)
    log_msg("Saved MSigDB ", release, " Hallmark sets to ", path, "; provenance in ", sidecar)
  }

  h <- msig[msig$gs_collection == "H", c("gs_name", "db_gene_symbol")]
  # the same HGNC namespace as the harmonised datasets (harmonise_symbols(), above)
  h$db_gene_symbol <- harmonise_symbols(h$db_gene_symbol)
  sets <- lapply(split(h$db_gene_symbol, h$gs_name), unique)
  if (length(sets) != 50L) {
    stop("MSigDB cache ", path, " yields ", length(sets), " Hallmark sets, not 50", call. = FALSE)
  }
  sets
}

# --- Gene symbol harmonisation ---

#' The feature table of a cohort (meta/features.tsv.gz), with the row name
#' each feature received: Seurat made repeated symbols unique (".1") and turned underscores
#' into dashes. Ensembl gene IDs are kept where the dataset deposits them (first column).
dataset_feature_table <- function(acc_dir) {
  raw <- file.path(acc_dir, "raw")
  # meta/features.tsv.gz: the deposit feature table mapped onto the object's rows
  cands <- c(file.path(acc_dir, "meta", "features.tsv.gz"),
             file.path(raw, "converted_10x", "features.tsv.gz"), file.path(raw, "10x", "features.tsv"),
             sort(Sys.glob(file.path(raw, "extracted", "*_features.tsv.gz"))),
             sort(Sys.glob(file.path(raw, "extracted", "*_genes.tsv.gz"))))
  f <- cands[file.exists(cands)][1]
  if (is.na(f)) stop("No feature file found under ", raw, call. = FALSE)
  ft <- utils::read.delim(f, header = FALSE, colClasses = "character", quote = "")
  id <- sub("\\.[0-9]+$", "", ft[[1]])
  has_ensembl <- mean(grepl("^ENSG[0-9]{11}$", id)) > 0.9
  data.frame(row = gsub("_", "-", make.unique(ft[[2]])), symbol = ft[[2]],
             ensembl = if (has_ensembl) id else NA_character_,
             file = f, stringsAsFactors = FALSE)
}

#' Map a cohort's Seurat object genes onto the HGNC reference (hgnc_table(), above):
#'   1. Ensembl gene ID -> HGNC approved symbol, where the dataset deposits IDs;
#'   2. otherwise, or when HGNC does not list the ID, the symbol by approved symbol, then a
#'      previous symbol, then an alias, each only when it names exactly one approved entry;
#'   3. unmapped features keep their Ensembl ID as name, or their own name without an ID;
#'   4. a feature excluded under its own name (is_excluded_gene) keeps that name when its
#'      HGNC symbol is not itself excluded, so no excluded gene re-enters the analysis.
#' Rows reaching the same symbol are summed (many-to-one); ambiguous symbols are never mapped
#' (one-to-many). Only the counts and cell metadata are kept; later steps normalise from counts.
harmonise_genes <- function(obj, acc, acc_dir) {
  obj <- safe_join_layers(obj)
  ft <- dataset_feature_table(acc_dir)
  rn <- rownames(obj)
  idx <- match(rn, ft$row)
  if (anyNA(idx)) stop(acc, ": ", sum(is.na(idx)), " genes of the object are not in ", ft$file[1],
                       " (e.g. ", paste(head(rn[is.na(idx)], 3), collapse = ", "), ")", call. = FALSE)
  ens <- ft$ensembl[idx]; sym <- ft$symbol[idx]
  H <- hgnc_table()
  target <- unname(H$ensembl[ens]); how <- ifelse(is.na(target), "unmapped", "ensembl")
  sm <- hgnc_map_symbols(sym)
  j <- is.na(target) & !is.na(sm$target)
  target[j] <- sm$target[j]; how[j] <- sm$how[j]
  u <- is.na(target)
  target[u] <- ifelse(is.na(ens[u]), rn[u], ens[u])
  keep <- is_excluded_gene(rn) & !is_excluded_gene(target)
  target[keep] <- rn[keep]; how[keep] <- paste0(how[keep], "; kept excluded name")
  many <- target %in% target[duplicated(target)]

  tab <- table(sub(";.*", "", how))
  log_msg("Gene harmonisation ", acc, " (", ft$file[1], "): ", length(rn), " genes; ",
          paste(names(tab), tab, sep = " ", collapse = ", "), "; renamed ", sum(target != rn),
          "; excluded names kept ", sum(keep), "; ", sum(many), " rows summed into ",
          length(unique(target[many])), " genes; ", length(unique(target)), " genes after")

  counts <- SeuratObject::LayerData(obj, assay = "RNA", layer = "counts")
  if (any(many)) {
    single <- counts[!many, , drop = FALSE]
    rownames(single) <- target[!many]
    f <- factor(target[many])
    A <- Matrix::sparseMatrix(i = as.integer(f), j = seq_along(f), x = 1,
                              dims = c(nlevels(f), length(f)))
    agg <- A %*% counts[many, , drop = FALSE]
    rownames(agg) <- levels(f)
    counts <- rbind(single, agg)
    rm(single, agg)
  } else {
    rownames(counts) <- target
  }
  meta <- obj@meta.data
  rm(obj); gc(verbose = FALSE)
  out <- SeuratObject::CreateSeuratObject(counts = methods::as(counts, "CsparseMatrix"),
                                          meta.data = meta, min.cells = 0, min.features = 0)
  stopifnot(identical(colnames(out), rownames(meta)))
  out
}

# --- Percent feature set ---

add_qc_metrics <- function(seu) {
  # Guard: a QC pattern that matches no gene (e.g. Ensembl IDs in the symbol column) would make percent.mt and
  # percent.ribo zero everywhere and the IQR bounds pass every cell; stop instead.
  n_mt   <- length(grep("^MT-", rownames(seu)))
  n_ribo <- length(grep("^RPL|^RPS", rownames(seu)))
  if (n_mt == 0 || n_ribo == 0) {
    stop(sprintf(paste0(
      "add_qc_metrics: QC pattern matched no features (MT- %d, RPL/RPS %d) over %d genes ",
      "starting %s. The matrix is almost certainly keyed by something other than gene ",
      "symbols - check that the feature file carries symbols, not Ensembl IDs. Refusing ",
      "to continue, because a zero-match fence passes every cell."),
      n_mt, n_ribo, nrow(seu), paste(utils::head(rownames(seu), 3), collapse = ", ")))
  }
  seu[["percent.mt"]] <- Seurat::PercentageFeatureSet(seu, pattern = "^MT-")
  seu[["percent.ribo"]] <- Seurat::PercentageFeatureSet(seu, pattern = "^RPL|^RPS")
  seu
}


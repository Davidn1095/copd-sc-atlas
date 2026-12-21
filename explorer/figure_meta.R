# Everything the page takes from the figures, computed with the figures' own code; writes $EXPLORER_BUILD/figure_meta.json.
#   comparisons   the columns of the figures in drawing order: panel A (main comparisons by tissue and group, each group's
#                 meta-analysis or combined composition fit at its end) and panel B (control vs control), with the labels
#                 of cmp_label(), GROUP_WORD and TISSUE_WORD (pipeline_py/lib/figure_labels.R, figure_groups.R)
#   composition   every fit and cell type of the composition figure with its log2 fold change and state (composition_states(),
#                 figure_groups.R): state "every reference" or "provisional"
#   gene sets     the set order (set_order()), pw_label() names and the NES limit of the pathways figure
#   colours       cell types (lineage shades, by evaluating the atlas section of pipeline_py/11_figures.R up to its colour keys), cohorts
#                 (COHORT_COLOURS), composition and gene set ramps (COMP_RAMP, COMP_POS), significant-gene counts (COUNT_RAMP)
# Inputs: $EXPLORER_TISSUES (the tissue folders, one per tissue), the curated tables of data/curated/.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
TIS_DIR <- Sys.getenv("EXPLORER_TISSUES"); OUT <- Sys.getenv("EXPLORER_BUILD")
stopifnot(nzchar(TIS_DIR), nzchar(OUT))
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_functions.R"))
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(jsonlite) })
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_groups.R"))

# ---- comparisons, as the composition and genes figures order them
CMP <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#"); CMP <- CMP[CMP$role == "main", ]
ord <- cohort_order(unique(CMP$cohort))
CMP <- CMP[order(match(CMP$tissue, names(TISSUE_WORD)), match(CMP$group, GROUP_ORDER), match(CMP$cohort, ord), CMP$comparison), ]
slots <- function(S, panel) data.frame(panel = panel, id = S$id, kind = S$kind, tissue = S$tissue, tissue_label = unname(TISSUE_WORD[S$tissue]),
                                       group = S$group, group_label = vapply(S$group, function(g) GROUP_WORD[[g]], ""), label = S$label)
pdf(NULL)   # mmw() measures text widths
SA_META <- group_slots(CMP, "meta")
FITS <- composition_fits(unique(CMP$tissue))
SA_COMB <- group_slots(CMP[CMP$comparison %in% FITS, ], "combined")
SB <- ctrl_slots("meta"); SB_COMB <- ctrl_slots("combined")   # panel B with its group's meta-analysis and combined fit

# ---- composition: the states and drawing rule of the composition figure
KEEP <- c("fit", "cell_type", "tissue", "lfc", "state")
CA <- composition_states(SA_COMB, unique(CMP$tissue), "explorer A")[, KEEP]
CB <- composition_states(SB_COMB, "parenchyma", "explorer B")[, KEEP]
COMP <- rbind(cbind(panel = "A", CA), cbind(panel = "B", CB))
COMP$drawn <- COMP$state %in% c("every reference", "provisional")
# ---- gene sets: the order of the gene_sets figure (set_order() over the main comparisons; sets with no call follow by name),
# pw_label() names, and the NES limit of the pathways figure (min(3, the largest |NES| coloured, rounded up to 0.5))
K <- set_calls(unique(c(SA_META$id, SB$id)), unique(CMP$tissue))
SO <- set_order(K, CMP$comparison)
GSALL <- do.call(rbind, lapply(unique(CMP$tissue), function(t) rd(gzfile(file.path(TIS_DIR, t, "02_integration", "07_gene_sets", "gsea.tsv.gz")))))
SETS <- c(SO$set[SO$set %in% K$set[K$call != "None"]], sort(setdiff(unique(GSALL$set), SO$set[SO$set %in% K$set[K$call != "None"]])))
SIG <- GSALL[is.finite(GSALL$padj) & GSALL$padj < 0.05 & is.finite(GSALL$nes), ]
GENE_SETS <- data.frame(set = SETS, label = pw_label(SETS))
NES_LIM <- min(3, ceiling(max(abs(SIG$nes)) * 2) / 2)
COLS <- rbind(slots(SA_META, "A"), slots(SB, "B")); COMP_COLS <- rbind(slots(SA_COMB, "A"), slots(SB_COMB, "B"))   # before the atlas section sources figure_labels.R again

# ---- cell-type colours: the atlas section of pipeline_py/11_figures.R evaluated from its start to its colour keys (key_of), its tissue folder set to ours
ex <- parse(file.path(PROJECT_ROOT, "pipeline_py", "11_figures.R"), keep.source = FALSE)
ex <- as.list(Filter(function(e) is.call(e) && length(e) == 3 && identical(e[[2]], quote(fig_atlas)), as.list(ex))[[1]][[3]][[3]])[-1]   # the body of fig_atlas()
env <- new.env(); assign("PROJECT_ROOT", PROJECT_ROOT, envir = env)
for (e in ex) {
  txt <- paste(deparse(e), collapse = " ")
  eval(e, env)
  if (grepl("^TIS <- ", txt)) assign("TIS", TIS_DIR, envir = env)
  if (grepl("^key_of <- ", txt)) break
}
CT <- rbind(cbind(tissue_set = "lung", env$LL[, c("label", "lineage", "colour", "number")]),
            cbind(tissue_set = "blood", env$BLD[, c("label", "lineage", "colour", "number")]))

M <- list(
  comparisons = COLS,
  composition_columns = COMP_COLS,
  composition = COMP,
  cell_types = CT,
  cohorts = data.frame(cohort = names(COHORT_COLOURS), label = unname(COHORT_LABEL[names(COHORT_COLOURS)]), colour = unname(COHORT_COLOURS)),
  cohort_order = cohort_order(names(COHORT_COLOURS)),
  tissues = data.frame(tissue = names(TISSUE_WORD), label = unname(TISSUE_WORD)),
  gene_sets = GENE_SETS, nes_lim = NES_LIM,
  ramps = list(comp = COMP_RAMP, comp_pos = COMP_POS, count = COUNT_RAMP, not_testable = COL_NOT_TESTABLE,
               up = COL_BLOOD, down = COL_DATA, ink = COL_INK))
writeLines(toJSON(M, dataframe = "columns", auto_unbox = TRUE, digits = NA, na = "null"), file.path(OUT, "figure_meta.json"))
log_msg("figure_meta.json: ", nrow(M$comparisons), " comparison columns, ", nrow(COMP), " composition rows, ", nrow(CT), " cell types")

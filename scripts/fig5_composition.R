#!/usr/bin/env Rscript
################################################################################
# fig5_composition.R -- Figure 3, cell-type composition (step 10).
#   A  COPD vs control: the main comparisons with a composition fit, grouped by tissue and comparison group, a "Combined" column
#      (the group's combined fit) at the end of each group that has one, set off by a thin black line;
#      rows the cell types with an effect drawn; a dot per credible effect (FDR 0.2) coloured by direction and sized by |log2FC|;
#      an effect is drawn when credible in the fit and with every alternative reference of step 10 (filled), a fit step 10 does
#      not refit draws its effects as rings (provisional); a fit not usable draws nothing
#   B  control vs control (Villasenor2023_ctrl, Zhang2025_ua_dnaz): as A, on A's rows and dot size scale
# Layout: column labels of cmp_label() (labels.R), tissue and group headings on bracket lines above the panels, the column width and
# the arrangement of A and B shared with fig4_genes.R and fig6_gene_sets.R (scripts/lib/fig_groups.R); A and B share their rows
# (cell types with an effect drawn in either).
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/{10_composition/composition.tsv,
#   10_composition_references/reference_sensitivity.tsv}, pipeline_py/inputs/comparisons.tsv, data/curated/cohorts.tsv,
#   data/curated/study_search/screening.tsv, data/references/hlca/hlca_hierarchy.tsv
# Output: manuscript/figures/Fig5_composition.pdf (180 mm wide); the numbers plotted in $FIG5_TABLES (default tempdir())
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
TD <- Sys.getenv("FIG5_TABLES", tempdir()); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)   # text is measured below; no Rplots.pdf in the working directory
source(file.path(PROJECT_ROOT, "scripts", "lib", "fig_groups.R"))
ROW <- 2.55   # row height (mm)

# ---- columns: the main comparisons with a composition fit, with their groups' combined fits (A); the control
# vs control comparisons (B)
CMP <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#"); CMP <- CMP[CMP$role == "main", ]
stopifnot(all(CMP$group %in% GROUP_ORDER))
ord <- cohort_order(unique(CMP$cohort))
CMP <- CMP[order(match(CMP$tissue, names(TISSUE_WORD)), match(CMP$group, GROUP_ORDER), match(CMP$cohort, ord), CMP$comparison), ]
FITS <- composition_fits(unique(CMP$tissue))
log_msg("Fig 5A: main comparisons without a composition fit, left out: ", if (all(CMP$comparison %in% FITS)) "none" else paste(setdiff(CMP$comparison, FITS), collapse = ", "))
SA <- group_slots(CMP[CMP$comparison %in% FITS, ], "combined")
SB <- ctrl_slots("combined"); stopifnot(all(SB$id %in% composition_fits("parenchyma")))
XLA <- c(0.5, max(SA$x) + 0.5); XLB <- c(0.5, max(SB$x) + 0.5)

# ---- effects drawn and rows: the cell types with an effect drawn in A or B (comp_rows()); one dot size scale for A and B
KEEP <- c("fit", "cell_type", "tissue", "lfc", "state")
drawn <- function(CP, S) { d <- CP[CP$state %in% c("every reference", "provisional"), KEEP]; d$x <- S$x[match(d$fit, S$id)]; d }
DA <- drawn(composition_states(SA, unique(CMP$tissue), "Fig 5A"), SA)
DB <- drawn(composition_states(SB, "parenchyma", "Fig 5B"), SB)
ROWS <- comp_rows(rbind(DA, DB))
LIM <- max(abs(c(DA$lfc, DB$lfc)))

# ==== panels: headings over each panel, the dots under them
TW <- COL_W; RA <- brackets(SA, TW); RB <- brackets(SB, TW); n1 <- max(RA$n1, RB$n1); n2 <- max(RA$n2, RB$n2)
hA <- header_plot(RA, XLA, n1, n2); hB <- header_plot(RB, XLB, n1, n2)
NOL <- theme(legend.position = "none")
pA <- dot_plot(DA, ROWS, SA, XLA, LIM, TRUE, "Fig 5A")
T5 <- two_panels(list(list(a = hA$p, b = hB$p, top = 1), list(a = pA + NOL, b = dot_plot(DB, ROWS, SB, XLB, LIM, FALSE, "Fig 5B") + NOL, top = 1)),
                 c(hA$h, (diff(range(ROWS$y)) + 1) * ROW), max(SA$x), max(SB$x), overhang(RA, XLA), overhang(RB, XLB))
log_msg("Fig 5: column ", COL_W, " mm; ", nrow(ROWS), " rows")
draw_two(file.path(OUTF, "Fig5_composition.pdf"), T5, list(legend_of(pA, legend.box = "horizontal", legend.box.just = "top")))

# ---- the numbers plotted
write.table(rbind(DA, DB)[, c("tissue", "fit", "cell_type", "lfc", "state")], file.path(TD, "fig5_effects.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("tables written to ", TD)

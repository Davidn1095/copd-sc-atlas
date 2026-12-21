#!/usr/bin/env Rscript
################################################################################
# fig6_gene_sets.R -- Figure 5, the Hallmark gene sets (step 07), one call per comparison and set.
#   A  COPD vs control: columns the main comparisons grouped by tissue and comparison group, a "Meta-analysis"
#      column at the end of each group with a group meta-analysis (step 07 on the z statistic of the group's meta-analysis, step
#      06), set off by a thin black line; rows the Hallmark sets, ordered by agreement across the main comparisons (|up - down|
#      descending, then the comparisons split between directions ascending, then name); one
#      tile per set and column with its direction call: up when significant up (BH < 0.05) in at least one DE cell type and down
#      in none, down the reverse, both, none. Sets with no call in any column of A or B are left out
#   B  control vs control: the two control vs control comparisons (Villasenor2023_ctrl, Zhang2025_ua_dnaz),
#      a block of columns to the right of A, sharing A's rows
# Layout: sets as rows, comparisons as columns (labels at 45 degrees, cmp_label() of labels.R); tissue and group headings on
# bracket lines above the columns; the column width and the arrangement of A and B shared with fig4_genes.R and
# fig5_composition.R (scripts/lib/fig_groups.R).
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/07_gene_sets/gsea.tsv.gz, pipeline_py/inputs/comparisons.tsv,
#   data/curated/cohorts.tsv, data/curated/study_search/screening.tsv, data/references/hlca/hlca_hierarchy.tsv
# Output: manuscript/figures/Fig6_gene_sets.pdf (180 mm wide); the numbers plotted in $FIG6_TABLES (default tempdir())
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
TD <- Sys.getenv("FIG6_TABLES", tempdir()); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)
source(file.path(PROJECT_ROOT, "scripts", "lib", "fig_groups.R"))
FSR <- BASE_SIZE   # set names (rows)
CH <- 3.2          # row height (mm)

# ---- columns: the main comparisons with their groups' meta-analyses (A); the control vs control comparisons (B)
CMP <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#"); CMP <- CMP[CMP$role == "main", ]
stopifnot(all(CMP$group %in% GROUP_ORDER))
ord <- cohort_order(unique(CMP$cohort))
CMP <- CMP[order(match(CMP$tissue, names(TISSUE_WORD)), match(CMP$group, GROUP_ORDER), match(CMP$cohort, ord), CMP$comparison), ]
SA <- group_slots(CMP, "meta"); SB <- ctrl_slots("meta")

# ---- calls and set order (as before); sets with no call in any column are left out (Pancreas beta cells)
K <- set_calls(unique(c(SA$id, SB$id)), unique(CMP$tissue))
SO <- set_order(K, CMP$comparison); SETS <- SO$set
NOCALL <- setdiff(SETS, K$set[K$call != "None"]); SETS <- setdiff(SETS, NOCALL); K <- K[K$set %in% SETS, ]
log_msg("Fig 6: sets without a call in any column, left out: ", paste(NOCALL, collapse = ", "))
for (g in c(names(META), CTRL_STEP_GROUP)) { k <- K[K$comparison == c(META, setNames(CTRL_META, CTRL_STEP_GROUP))[[g]], ]
  log_msg("Fig 6A meta-analysis ", g, ": up ", sum(k$call == "Up"), ", down ", sum(k$call == "Down"), ", both ", sum(k$call == "Both"),
          ", none ", sum(k$call == "None"), " of ", nrow(k), " sets shown") }
K$y <- -match(K$set, SETS); K$call <- factor(K$call, levels = names(DIR_COLOURS))

# ---- panels: tiles with frames per group and a thin line before a meta-analysis that follows comparisons; headings above
tile_plot <- function(S, row_labels) {
  T <- K[K$comparison %in% S$id, ]; T$x <- S$x[match(T$comparison, S$id)]; yr <- c(-length(SETS) - 0.5, -0.5)
  ggplot(T, aes(x, y)) +
    geom_tile(aes(fill = call), width = 1, height = 1, colour = TILE_GAP, linewidth = TILE_GAP_LW) +
    geom_rect(data = frames(S), aes(xmin = x0, xmax = x1, ymin = yr[1], ymax = yr[2]), fill = NA, colour = COL_INK, linewidth = FRAME_LW, inherit.aes = FALSE) +
    geom_segment(data = data.frame(x = seps(S)), aes(x = x, xend = x, y = yr[1], yend = yr[2]), linewidth = SEP_LW, colour = COL_INK, inherit.aes = FALSE) +
    scale_fill_manual(values = DIR_COLOURS, drop = FALSE, name = NULL, guide = guide_legend(nrow = 1, override.aes = list(colour = NA))) +
    scale_x_continuous(breaks = S$x, labels = S$label) +
    scale_y_continuous(breaks = if (row_labels) -seq_along(SETS) else NULL, labels = if (row_labels) pw_label(SETS) else NULL, expand = c(0, 0)) +
    coord_cartesian(xlim = c(0.5, max(S$x) + 0.5), ylim = yr, expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) + theme_nature() +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = FSR), axis.text.x = col_label_text(FS)) }
pA <- tile_plot(SA, TRUE)
TW <- COL_W; RA <- brackets(SA, TW); RB <- brackets(SB, TW); n1 <- max(RA$n1, RB$n1); n2 <- max(RA$n2, RB$n2)
hA <- header_plot(RA, c(0.5, max(SA$x) + 0.5), n1, n2); hB <- header_plot(RB, c(0.5, max(SB$x) + 0.5), n1, n2)
NOL <- theme(legend.position = "none")
T6 <- two_panels(list(list(a = hA$p, b = hB$p, top = 1), list(a = pA + NOL, b = tile_plot(SB, FALSE) + NOL, top = 1)),
                 c(hA$h, length(SETS) * CH), max(SA$x), max(SB$x), overhang(RA, c(0.5, max(SA$x) + 0.5)), overhang(RB, c(0.5, max(SB$x) + 0.5)))
log_msg("Fig 6: ", length(SETS), " sets x ", nrow(SA), " + ", nrow(SB), " columns; column ", COL_W, " mm, row ", CH, " mm")
draw_two(file.path(OUTF, "Fig6_gene_sets.pdf"), T6, list(legend_of(pA, legend.box = "horizontal", legend.box.just = "top")))

# ---- the numbers plotted
write.table(K[, c("comparison", "set", "tested", "up", "down", "call")], file.path(TD, "fig6_calls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(SO, file.path(TD, "fig6_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("tables written to ", TD)

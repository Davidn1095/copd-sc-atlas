#!/usr/bin/env Rscript
################################################################################
# fig4_genes.R -- Figure 4, significant genes by cell type.
#   A  COPD vs control: significant genes (BH < 0.05, step 05 cell_types.tsv) per DE cell type (rows) and main comparison
#      (columns), grouped by tissue and comparison group, one frame per group; blank = not tested,
#      light grey = tested with none, COUNT_RAMP (log scale) = one or more. A "Meta-analysis" column at the end of each group with a
#      group meta-analysis: its significant genes per cell type (step 06 meta.tsv.gz, BH < 0.05, over the cell types included and
#      tested), set off by a thin black line. Marginal bars above the columns: per comparison the significant gene and cell-type
#      pairs (the column's sum), log axis, rounded bars, inside a lighter bar of the pairs also significant in the same direction
#      in at least one other main comparison (step 08's coincidence: lung comparisons across tissues, blood apart), the two counts
#      stacked above the bar; no bar over the meta-analysis column
#   B  control vs control (Villasenor2023_ctrl, Zhang2025_ua_dnaz; step 05): as A, on A's rows and colour scale; bars with the
#      total only
# Layout: column labels of cmp_label() (labels.R), tissue and group headings on bracket lines above the bars, the column width and
# the arrangement of A and B shared with fig5_composition.R and fig6_gene_sets.R (scripts/lib/fig_groups.R); A and B share their
# rows (cell types with a significant gene in either); bars 15 mm from 1 to 10,000.
# Two further panels (coincidence by number of cohorts, pi1 matrix) are drawn with FIG4_OLD_PANELS=1.
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/{05_differential_expression/<comparison>/cell_types.tsv,
#   06_meta_analysis/{groups.tsv,<group>/meta.tsv.gz,<group>/cell_types.tsv}}, results/replication/coincidence_pairs.tsv (and
#   pi1_pairs.tsv, pi1_loo_meta.tsv for the further panels), pipeline_py/inputs/comparisons.tsv, data/curated/cohorts.tsv,
#   data/curated/study_search/screening.tsv, data/references/hlca/hlca_hierarchy.tsv
# Output: manuscript/figures/Fig4_genes.pdf (180 mm wide); the numbers plotted in $FIG4_TABLES (default tempdir())
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures"); CUR <- file.path(PROJECT_ROOT, "data", "curated")
RP <- file.path(PROJECT_ROOT, "results", "replication")
TD <- Sys.getenv("FIG4_TABLES", tempdir()); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
MIN_P <- 50   # minimum p-values per pi1 estimate
FS <- BASE_SIZE - 1
pdf(NULL)   # text is measured below; no Rplots.pdf in the working directory
source(file.path(PROJECT_ROOT, "scripts", "lib", "fig_groups.R"))

# ---- cohorts: "first author year"; tissue, then year and first author
CO <- rd(file.path(CUR, "cohorts.tsv"), "#")
TIS <- setNames(CO$tissue, CO$cohort)
# ---- main comparisons: labels from cmp_label() of labels.R; group labels from comparison_label() of the group's sources
CMP <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#"); CMP <- CMP[CMP$role == "main", ]
stopifnot(all(CMP$group %in% GROUP_ORDER))
CMP_LABEL <- cmp_label(CMP)
TISC <- setNames(CMP$tissue, CMP$comparison); STUDY <- setNames(CMP$cohort, CMP$comparison)

# ==== further panels: coincidence by number of cohorts and the pi1 matrix. Run with FIG4_OLD_PANELS=1; the PDF goes to
# FIG4_OLD_OUT (default a temporary folder)
if (Sys.getenv("FIG4_OLD_PANELS") == "1") {
# ---- A: coincidence. x: number of cohorts; at 2 or more, two bars (within one tissue, across tissues), zeros shown as 0
C <- rd(file.path(RP, "coincidence_pairs.tsv"))
C$k <- pmin(C$coincide, 4)
GRP <- c(lung = "Parenchyma, distal\nairway, BAL", blood = "Blood")
A <- do.call(rbind, lapply(names(GRP), function(g) {
  ks <- if (g == "lung") 1:4 else 1:2       # two blood cohorts: a pair can coincide in two at most
  do.call(rbind, lapply(ks, function(k) {
    sp <- if (k == 1) "one cohort" else c("within one tissue", "across tissues")
    if (g == "blood" && k > 1) sp <- "within one tissue"
    data.frame(grp = GRP[[g]], k = k, span = sp,
               n = vapply(sp, function(z) sum(C$group == g & C$k == k & C$span == z), 0),
               x = k + if (length(sp) == 2) c(-0.2, 0.2) else 0)
  }))
}))
A$grp <- factor(A$grp, levels = GRP); A$span <- factor(A$span, levels = c("one cohort", "within one tissue", "across tissues"))
A$top <- pmax(A$n, 1)
pA <- ggplot(A) +
  geom_rect(data = A[A$n > 0, ], aes(xmin = x - ifelse(span == "one cohort", 0.3, 0.18), xmax = x + ifelse(span == "one cohort", 0.3, 0.18),
                                     ymin = 1, ymax = n, fill = span)) +
  geom_text(aes(x, top * 1.3, label = format(n, big.mark = ",")), size = FS / .pt, vjust = 0, family = FONT_FAMILY) +
  scale_fill_manual(values = c("one cohort" = COL_ONE_COHORT, "within one tissue" = COL_WITHIN, "across tissues" = COL_ACROSS), name = NULL, drop = FALSE) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_continuous(breaks = 1:4, labels = c("1", "2", "3", "4+"), expand = expansion(add = 0.45)) +
  scale_y_log10(limits = c(1, 3e4), breaks = c(1, 10, 100, 1000, 10000), labels = c("1", "10", "100", "1,000", "10,000"), expand = c(0, 0)) +
  facet_grid(. ~ grp, scales = "free_x", space = "free_x") +
  labs(x = "Cohorts, significant in the same direction", y = "Gene and cell-type pairs") + theme_nature() +
  theme(strip.text = element_text(size = FS, face = "bold"), legend.position = "bottom", legend.justification = "left",
        legend.key.size = HEAT_KEY, legend.text = element_text(size = FS), legend.margin = margin(0, 0, 0, 0),
        panel.grid.major.y = element_line(colour = COL_GRID, linewidth = 0.25), panel.spacing = unit(2, "mm"))

# ---- B: pi1 matrix (lung cohorts) and the leave-one-out margin
P <- rd(file.path(RP, "pi1_pairs.tsv")); P <- P[P$group == "lung", ]
M <- rd(file.path(RP, "pi1_loo_meta.tsv"))
LC <- cohort_order(unique(c(P$discovery, P$replication))); LAB <- COHORT_LABEL[LC]
P$est <- P$p_values >= MIN_P & !is.na(P$pi1)
P$row <- factor(COHORT_LABEL[P$discovery], levels = rev(LAB)); P$col <- factor(COHORT_LABEL[P$replication], levels = LAB)
P$tr <- factor(TISSUE_WORD[TIS[P$discovery]], levels = TISSUE_WORD); P$tc <- factor(TISSUE_WORD[TIS[P$replication]], levels = TISSUE_WORD)
txt <- function(v) sub("^0\\.", ".", sprintf("%.2f", v))
ink <- function(v) ifelse(v > 0.55, COL_PAPER, COL_INK)
fill_pi1 <- scale_fill_gradientn(colours = PI1_RAMP, values = c(0, 1/3, 2/3, 1), limits = c(0, 1), breaks = c(0, 0.5, 1),
                                 labels = c("0", "0.5", "1"), name = expression(pi[1]), na.value = COL_NOT_TESTABLE)
P$f <- ifelse(P$est, P$pi1, NA)
# margin: one column, parenchyma rows only (the other tissues have no other cohorts of their own tissue)
MCOL <- "Meta-analysis of the others"
M <- M[TIS[M$cohort] == "parenchyma", ]
Mg <- data.frame(row = factor(COHORT_LABEL[M$cohort], levels = rev(LAB)), col = MCOL, pi1 = M$pi1, p_values = M$p_values,
                 est = M$p_values >= MIN_P & !is.na(M$pi1), tr = factor("Parenchyma", levels = TISSUE_WORD), tc = "meta")
Mg$f <- ifelse(Mg$est, Mg$pi1, NA)
log_msg("Fig 4 margin: estimable ", sum(Mg$est), " of ", nrow(Mg))
P$tc <- as.character(P$tc)
PB <- rbind(P[, c("row", "col", "pi1", "est", "f", "tr", "tc")], Mg[, c("row", "col", "pi1", "est", "f", "tr", "tc")])
PB$tc <- factor(PB$tc, levels = c(TISSUE_WORD, "meta")); PB$col <- factor(PB$col, levels = c(LAB, MCOL))
P <- PB
pB <- ggplot(P, aes(col, row)) +
  geom_tile(aes(fill = f), colour = TILE_GAP, linewidth = TILE_GAP_LW) +
  geom_text(data = P[P$est, ], aes(label = txt(pi1), colour = I(ink(pi1))), size = (FS - 1) / .pt, family = FONT_FAMILY) +
  fill_pi1 + facet_grid(tr ~ tc, scales = "free", space = "free") +
  scale_x_discrete(position = "top", expand = c(0, 0), labels = function(x) sub("^Meta-analysis of the other", "Meta-analysis of the\nother", x)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Replication cohort", y = "Discovery cohort") + theme_nature() +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0), strip.text = element_blank(), panel.spacing.y = unit(0.8, "mm"),
        panel.spacing.x = unit(0.8, "mm"),
        panel.border = element_rect(fill = NA, colour = COL_INK, linewidth = FRAME_LW), axis.ticks = element_blank(),
        legend.position = "bottom", legend.justification = "left", legend.key.height = HEAT_KEY, legend.key.width = unit(8, "mm"),
        legend.title = element_text(size = FS), legend.text = element_text(size = FS), plot.margin = margin(2, 24, 2, 2))
log_msg("Fig 4: cells estimable at ", MIN_P, " p-values: ", sum(P$est), " of ", nrow(P))

p <- (pA | pB) + plot_layout(widths = c(0.55, 1.6)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = BASE_SIZE + 1, face = "bold"))
save_nature_fig(p, Sys.getenv("FIG4_OLD_OUT", file.path(tempdir(), "Fig4_old_agreement_panels.pdf")), width = FIG_WIDTH, height = 105 / 25.4)
}

# ==== columns (slots of fig_groups.R): A the main comparisons grouped by tissue and comparison group (year, then first author),
# with a "Meta-analysis" column for a group with a group meta-analysis; B the two control vs control comparisons
ord <- cohort_order(unique(CMP$cohort))
CMP <- CMP[order(match(CMP$tissue, names(TISSUE_WORD)), match(CMP$group, GROUP_ORDER), match(CMP$cohort, ord), CMP$comparison), ]
SA <- group_slots(CMP, "meta"); SB <- ctrl_slots("meta")
XLA <- c(0.5, max(SA$x) + 0.5); XLB <- c(0.5, max(SB$x) + 0.5)

# ==== counts. Comparisons (A, B): step 05's significant genes per DE cell type tested; group meta-analyses: step 06's genes at
# BH < 0.05 per cell type included and tested
TISA <- setNames(CMP_TSV$tissue, CMP_TSV$comparison)
de_counts <- function(ids) do.call(rbind, lapply(ids, function(c) {
  d <- rd(file.path(TIS_DIR, TISA[[c]], "02_integration", "05_differential_expression", c, "cell_types.tsv")); t <- as.logical(d$tested)
  v <- as.numeric(d[["adj_p_below_0.05"]][t]); data.frame(id = c, cell_type = d$cell_type[t], n = ifelse(is.na(v), 0, v), blood = TISA[[c]] == "blood") }))
CT <- de_counts(CMP$comparison); CTB <- de_counts(CTRL)
# step 06 per tissue and the control vs control group of panel B
meta_counts <- function(g, id, tissue, members) {
  D <- file.path(TIS_DIR, tissue, "02_integration", "06_meta_analysis"); GT <- rd(file.path(D, "groups.tsv"))
  stopifnot(GT$analysis[GT$group == g] == "meta-analysis", setequal(strsplit(GT$comparisons[GT$group == g], ",")[[1]], members))
  m <- rd(gzfile(file.path(D, g, "meta.tsv.gz"))); ct <- rd(file.path(D, g, "cell_types.tsv"))
  ct <- ct[as.logical(ct$included) & ct$cell_type %in% m$cell_type, ]
  r <- data.frame(id = id, cell_type = ct$cell_type, n = vapply(ct$cell_type, function(c) sum(m$adj_p_value[m$cell_type == c] < 0.05, na.rm = TRUE), 0),
                  blood = tissue == "blood")
  stopifnot(sum(r$n) == GT$significant[GT$group == g])   # the per cell type counts add up to step 06's total
  r }
MC <- do.call(rbind, lapply(names(META), function(g) meta_counts(g, META[[g]], META_TISSUE[[g]], CMP$comparison[CMP$group == g])))
MCB <- meta_counts(CTRL_STEP_GROUP, CTRL_META, "parenchyma", CTRL)
MT <- tapply(MC$n, MC$id, sum)[META]
log_msg("Fig 4A meta-analysis totals (for the text): ", paste0(names(META), " ", MT, collapse = "; "), "; Fig 4B: ", CTRL_STEP_GROUP, " ", sum(MCB$n))
# bar totals; coincidence (step 08): a comparison's significant pair is counted when another main comparison of its family (lung
# comparisons across tissues, blood apart) is significant for the same gene and DE cell type in the same direction
total <- function(T, ids) vapply(ids, function(c) sum(T$n[T$id == c]), 0)
HA <- data.frame(id = CMP$comparison, hits = total(CT, CMP$comparison))
CPP <- rd(file.path(RP, "coincidence_pairs.tsv"))
inlist <- function(v, c) vapply(strsplit(ifelse(is.na(v), "", v), ","), function(z) c %in% z, TRUE)
HA$sig05e <- vapply(HA$id, function(c) sum(inlist(CPP$up_cohorts, c) | inlist(CPP$down_cohorts, c)), 0)
HA$coincide <- vapply(HA$id, function(c) sum((inlist(CPP$up_cohorts, c) & CPP$n_up >= 2) | (inlist(CPP$down_cohorts, c) & CPP$n_down >= 2)), 0)
stopifnot(all(HA$sig05e == HA$hits))   # step 08 counts every significant pair of step 05
HB <- data.frame(id = CTRL, hits = total(CTB, CTRL), coincide = NA)
log_msg("Fig 4A: ", paste(sprintf("%s %d, also in another comparison %d", HA$id, HA$hits, HA$coincide), collapse = "; "))
log_msg("Fig 4B: ", paste(sprintf("%s %d", HB$id, HB$hits), collapse = "; "))

# ---- rows of A and B: the DE cell types with a significant gene in some column of A or B, in lung_order() of
# labels.R; blood labels that match a lung DE cell type share its row, the others form a blood block after a small gap
ALL <- rbind(CT, MC, CTB, MCB)
LL <- lung_order(sort(unique(ALL$cell_type[!ALL$blood])))
blood_ct <- unique(ALL$cell_type[ALL$blood]); stopifnot(all(blood_ct %in% BL_ORDER))
blood_only <- BL_ORDER[BL_ORDER %in% setdiff(blood_ct, LL)]
ROWS <- data.frame(cell_type = c(LL, blood_only), block = c(rep("lung", length(LL)), rep("blood", length(blood_only))))
ROWS <- ROWS[ROWS$cell_type %in% ALL$cell_type[ALL$n > 0], ]
ROWS$y <- -(seq_len(nrow(ROWS)) + ifelse(ROWS$block == "blood", 0.6, 0))
shown <- ALL[ALL$cell_type %in% ROWS$cell_type, ]
stopifnot(all(total(shown, HA$id) == HA$hits), all(total(shown, HB$id) == HB$hits), all(total(shown, META) == MT), total(shown, CTRL_META) == sum(MCB$n))   # dropped rows hold zeros only
FL <- c(1, max(ALL$n))   # one colour scale for A and B

# ==== panels
ROW <- 2.55   # row height (mm)
ink <- function(v) ifelse(!is.na(v) & v >= 20, COL_PAPER, COL_INK)
mat_plot <- function(T, S, XL, row_labels) {   # A and B: counts per cell type and column
  T <- T[T$cell_type %in% ROWS$cell_type, ]; T$x <- S$x[match(T$id, S$id)]; T$y <- ROWS$y[match(T$cell_type, ROWS$cell_type)]
  stopifnot(!anyNA(T$x), !anyNA(T$y)); T$f <- ifelse(T$n > 0, T$n, NA); yr <- range(ROWS$y) + c(-0.5, 0.5)
  ggplot(T, aes(x, y)) +
    geom_tile(aes(fill = f), width = 1, height = 1, colour = TILE_GAP, linewidth = TILE_GAP_LW) +
    geom_rect(data = frames(S), aes(xmin = x0, xmax = x1, ymin = yr[1], ymax = yr[2]), fill = NA, colour = COL_INK, linewidth = FRAME_LW, inherit.aes = FALSE) +
    geom_segment(data = data.frame(x = seps(S)), aes(x = x, xend = x, y = yr[1], yend = yr[2]), linewidth = SEP_LW, colour = COL_INK, inherit.aes = FALSE) +
    geom_text(data = T[T$n > 0, ], aes(label = trimws(format(n, big.mark = ",")), colour = I(ink(f))), size = (FS - 1.5) / .pt, family = FONT_FAMILY) +
    # keys for the two states without a count (invisible carriers): grey "0", empty "Not tested"
    geom_point(data = data.frame(x = T$x[1], y = T$y[1], k = factor(c("0", "Not tested"), levels = c("0", "Not tested"))),
               aes(x, y, shape = k), size = 0, stroke = 0, alpha = 0, inherit.aes = FALSE) +
    scale_shape_manual(values = c("0" = 22, "Not tested" = 22), name = NULL) +
    guides(fill = guide_colourbar(order = 1, title.position = "top", barwidth = unit(20, "mm"), display = "rectangles"),  # vector colour bar
           shape = guide_legend(order = 2, ncol = 1, override.aes = list(size = 2.6, alpha = 1, fill = c(COL_NOT_TESTABLE, COL_PAPER), colour = c(COL_NOT_TESTABLE, COL_RULE), stroke = 0.3))) +
    scale_fill_gradientn(colours = COUNT_RAMP, trans = "log10", limits = FL, na.value = COL_NOT_TESTABLE, breaks = c(1, 10, 100, 1000),
                         labels = c("1", "10", "100", "1,000"), name = "Significant genes") +
    scale_x_continuous(breaks = S$x, labels = S$label) +
    scale_y_continuous(breaks = if (row_labels) ROWS$y else NULL, labels = if (row_labels) display(ROWS$cell_type) else NULL, expand = c(0, 0)) +
    coord_cartesian(xlim = XL, ylim = yr, expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) + theme_nature() +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = FS), axis.text.x = col_label_text(FS)) }

# bars (marginal to A and B): y in log10 units from X0 = 0.5 (a count of 1 stays visible), BZ mm from 0.5 to 10,000; the bars and
# their rounded corners (rbar()) built in mm from the column width TW; the counts (total, the coincidence in parentheses
# under it) stacked above each bar, raised above any bar or label they would touch; the tissue and group
# headings above them (bracket_layers() of fig_groups.R)
X0 <- 0.5; BZ <- 15; MPD <- BZ / (4 - log10(X0))
yu <- function(mm) log10(X0) + mm / MPD; ymm <- function(v) (log10(v) - log10(X0)) * MPD
BAR_MM <- 3.0; IN_MM <- 1.7; R_MM <- 0.9; R_IN <- 0.5; LFS <- FS - 0.5; LH <- LFS * 1.15 / .pt
bar_layout <- function(Hd, S, TW) {   # label positions (mm) of one bar panel
  Hd$x <- S$x[match(Hd$id, S$id)]; Hd <- Hd[order(Hd$x), ]
  Hd$tot <- trimws(format(Hd$hits, big.mark = ",")); Hd$inn <- ifelse(is.na(Hd$coincide), NA, sprintf("(%s)", trimws(format(Hd$coincide, big.mark = ","))))
  Hd$w <- pmax(mmw(Hd$tot, LFS), ifelse(is.na(Hd$inn), 0, mmw(ifelse(is.na(Hd$inn), "", Hd$inn), LFS, "bold")))
  Hd$h <- ifelse(is.na(Hd$inn), 1, 2) * LH
  OB <- data.frame(x0 = Hd$x * TW - BAR_MM / 2, x1 = Hd$x * TW + BAR_MM / 2, y0 = 0, y1 = ymm(pmax(Hd$hits, X0)))
  Hd$ly <- NA
  for (i in seq_len(nrow(Hd))) {
    x0 <- Hd$x[i] * TW - Hd$w[i] / 2 - 0.3; x1 <- x0 + Hd$w[i] + 0.6; y0 <- OB$y1[i] + 0.6
    repeat { hit <- OB$x0 < x1 & OB$x1 > x0 & OB$y1 > y0 & OB$y0 < y0 + Hd$h[i]; hit[i] <- FALSE
      if (!any(hit)) break; y0 <- max(OB$y1[hit]) + 0.4 }
    Hd$ly[i] <- y0; OB <- rbind(OB, data.frame(x0 = x0, x1 = x1, y0 = y0, y1 = y0 + Hd$h[i])) }
  list(H = Hd, top = max(Hd$ly + Hd$h)) }
bar_plot <- function(BL, BR, TW, Y, XL, legend, y_axis) {
  H <- BL$H; xr <- 1 / TW; yr <- 1 / MPD; HBAR <- Y[["top"]]
  mk <- function(w_mm, r_mm, top, tag) do.call(rbind, lapply(seq_len(nrow(H)), function(i) {
    if (is.na(top[i]) || top[i] <= X0) return(NULL)
    m <- rbar(H$x[i] - w_mm / 2 * xr, H$x[i] + w_mm / 2 * xr, log10(X0), log10(top[i]), r_mm * xr, r_mm * yr)
    data.frame(id = paste(tag, H$id[i]), x = m[, 1], y = m[, 2]) }))
  OUTER <- mk(BAR_MM, R_MM, H$hits, "o"); INNER <- mk(IN_MM, R_IN, H$coincide, "i")
  K <- factor(c("Significant", "In at least one other comparison"), levels = c("Significant", "In at least one other comparison"))
  p <- ggplot() +
    geom_polygon(data = OUTER, aes(x, y, group = id), fill = COL_BAR, colour = NA) +
    geom_text(data = H, aes(x = x, y = yu(ly + h - LH), label = tot), hjust = 0.5, vjust = 0, size = LFS / .pt, family = FONT_FAMILY) +
    bracket_layers(BR, Y, yu)
  if (!is.null(INNER)) p <- p + geom_polygon(data = INNER, aes(x, y, group = id), fill = COL_BAR_COINCIDE, colour = NA) +
    geom_text(data = H[!is.na(H$inn), ], aes(x = x, y = yu(ly), label = inn), hjust = 0.5, vjust = 0, size = LFS / .pt, family = FONT_FAMILY,
              colour = COL_BAR_COINCIDE_TEXT, fontface = "bold")
  if (legend) p <- p + geom_rect(data = data.frame(k = K), aes(xmin = -Inf, xmax = -Inf, ymin = log10(X0), ymax = log10(X0), fill = k)) +   # keys only
    scale_fill_manual(values = c("Significant" = COL_BAR, "In at least one other comparison" = COL_BAR_COINCIDE), name = NULL) +
    guides(fill = guide_legend(override.aes = list(colour = NA)))
  p + scale_x_continuous(breaks = NULL) +
    scale_y_continuous(breaks = log10(c(1, 10, 100, 1000, 10000)), labels = if (y_axis) c("1", "10", "100", "1,000", "10,000") else NULL) +
    coord_cartesian(xlim = XL, ylim = c(log10(X0), yu(HBAR)), expand = FALSE, clip = "off") +
    labs(x = NULL, y = if (y_axis) "Significant genes" else NULL) + theme_nature() +
    theme(axis.title.y = element_text(hjust = BZ / 2 / HBAR), panel.grid.major.y = element_line(colour = COL_GRID, linewidth = 0.25), axis.ticks = element_blank(),
          legend.position = "top", legend.justification = "left", legend.direction = "horizontal", legend.box.spacing = unit(1, "mm"),
          legend.key.size = HEAT_KEY, legend.text = element_text(size = FS), legend.margin = margin(0, 0, 0, 0)) }

TW <- COL_W
BA <- bar_layout(HA, SA, TW); BB <- bar_layout(HB, SB, TW); RA <- brackets(SA, TW); RB <- brackets(SB, TW)
Y <- bracket_y(max(BA$top, BB$top) + 2.5, max(RA$n1, RB$n1), max(RA$n2, RB$n2))
NOL <- theme(legend.position = "none")
pA <- mat_plot(rbind(CT, MC), SA, XLA, TRUE)
T4 <- two_panels(list(list(a = bar_plot(BA, RA, TW, Y, XLA, TRUE, TRUE), b = bar_plot(BB, RB, TW, Y, XLB, FALSE, FALSE), top = 1),
                      list(a = pA + NOL, b = mat_plot(rbind(CTB, MCB), SB, XLB, FALSE) + NOL, top = 1)),
                 c(Y[["top"]], (diff(range(ROWS$y)) + 1) * ROW), max(SA$x), max(SB$x), overhang(RA, XLA), overhang(RB, XLB))
log_msg("Fig 4: column ", COL_W, " mm; bars ", round(Y[["top"]]), " mm with their headings; ", nrow(ROWS), " rows")
draw_two(file.path(OUTF, "Fig4_genes.pdf"), T4, list(legend_of(pA, legend.box = "horizontal", legend.box.just = "top")))

# ---- the numbers plotted
wt <- function(x, f) write.table(x, file.path(TD, f), sep = "\t", quote = FALSE, row.names = FALSE)
wt(rbind(HA[, c("id", "hits", "coincide")], HB[, c("id", "hits", "coincide")]), "fig4_bars.tsv")
wt(shown[order(match(shown$id, c(SA$id, SB$id)), -shown$n), c("id", "cell_type", "n")], "fig4ab_cell_types.tsv")
log_msg("tables written to ", TD)

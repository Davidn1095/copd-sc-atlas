#!/usr/bin/env Rscript
################################################################################
# figS_pathways.R -- Supplementary Figure S2: Hallmark enrichment per main comparison and cell type ("cohort" in the code below
# means a comparison).
# One block per main comparison, control vs control comparison and group meta-analysis, its name above it in bold, grouped by
# tissue and comparison under the headings of the main figures (brackets() of scripts/lib/fig_groups.R); columns the cell types
# tested in that comparison (lung_order() and BL_ORDER of labels.R), rows the sets significant in at least one block, white where
# adjusted p >= 0.05, NES on vik without its pale middle, a black frame around each block, column labels at 45 degrees at the
# bottom. A4 landscape pages (267 x 180 mm of drawing area), one row of blocks per page, the set names once at the left of each
# row, the blocks of each page stretched to the full drawing width, one multi-page PDF.
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/07_gene_sets/gsea.tsv.gz (step 07), data/curated/cohorts.tsv,
#   data/curated/study_search/screening.tsv, pipeline_py/inputs/comparisons.tsv, data/references/hlca/hlca_hierarchy.tsv
# Outputs: manuscript/figures/FigS_pathways.pdf (A4 landscape pages); results/pathways/summary_comparisons.tsv and
#   summary_sets.tsv (counts)
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
PW <- file.path(PROJECT_ROOT, "results", "pathways")   # the plotted summaries
dir.create(PW, showWarnings = FALSE, recursive = TRUE)
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)   # measurements below need a device; no Rplots.pdf in the working directory
source(file.path(PROJECT_ROOT, "scripts", "lib", "fig_groups.R"))   # the control vs control group and the meta-analysis ids

# ---- blocks: the main comparisons, the two control vs control comparisons as a group after the explant group, and each group
# meta-analysis (step 07 on its Wald z) as a "Meta-analysis" block at the end of its group; labels (labels.R, fig_groups.R),
# groups and order
CALL <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#")
CMP <- CALL[CALL$role == "main", ]
CC <- CALL[match(CTRL, CALL$comparison), ]; stopifnot(!anyNA(CC$comparison)); CC$group <- CTRL_GROUP
U <- rbind(data.frame(cohort = CMP$comparison, study = CMP$cohort, tissue = CMP$tissue, group = CMP$group, kind = "comparison"),
           data.frame(cohort = CC$comparison, study = CC$cohort, tissue = CC$tissue, group = CC$group, kind = "comparison"),
           data.frame(cohort = unname(META), study = NA, tissue = unname(META_TISSUE[names(META)]), group = names(META), kind = "meta"),
           data.frame(cohort = CTRL_META, study = NA, tissue = "parenchyma", group = CTRL_GROUP, kind = "meta"))
STUDY <- setNames(U$study, U$cohort)
COHORT_LABEL <- c(cmp_label(CMP), cmp_label(CC), setNames(rep("Meta-analysis", length(META) + 1), c(unname(META), CTRL_META)))
TIS <- setNames(U$tissue, U$cohort)
GROUP_ORDER_S <- append(GROUP_ORDER, CTRL_GROUP, after = 1)
H <- data.frame(cohort = U$cohort, type = GROUP_WORD[U$group], type_rank = match(U$group, GROUP_ORDER_S), kind = U$kind); stopifnot(!anyNA(H$type_rank))
ord <- cohort_order(unique(CMP$cohort))
H$tissue <- factor(TISSUE_WORD[TIS[H$cohort]], levels = TISSUE_WORD)
H <- H[order(H$tissue, H$type_rank, H$kind == "meta", match(STUDY[H$cohort], ord), H$cohort), ]
H$grp <- paste(H$tissue, H$type, sep = "|")

# ---- GSEA (step 07): every block's results, NES as score
G <- do.call(rbind, lapply(unique(CMP$tissue), function(t) rd(gzfile(file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues", t, "02_integration",
  "07_gene_sets", "gsea.tsv.gz")))))
META_ALL <- c(META, setNames(CTRL_META, CTRL_STEP_GROUP))   # every meta-analysis block (step 07 unit -> block id)
G <- G[(G$unit_type == "comparison" & G$unit %in% U$cohort) | (G$unit_type == "meta-analysis" & G$unit %in% names(META_ALL)), ]
G$cohort <- ifelse(G$unit_type == "meta-analysis", META_ALL[G$unit], G$unit); G$score <- G$nes
stopifnot(setequal(unique(G$cohort), H$cohort))
G$sig <- !is.na(G$padj) & G$padj < 0.05
# rows: sets significant in at least one cohort and cell type; ordered by the number of main comparisons with a significant
# tile, then by the number of their significant tiles, then by name; a set significant only in the other blocks follows, in the
# same order over those blocks
S <- G[G$sig, ]
counts <- function(S) { if (!nrow(S)) return(NULL); x <- do.call(rbind, lapply(split(S, S$set), function(d) data.frame(set = d$set[1], n_coh = length(unique(d$cohort)),
  n_tiles = nrow(d), n_pos = length(unique(d$cohort[d$score > 0])), n_neg = length(unique(d$cohort[d$score < 0])))))
  x[order(-x$n_coh, -x$n_tiles, x$set), ] }
cnt <- counts(S[S$cohort %in% CMP$comparison, ])
extra <- counts(S[!S$set %in% cnt$set, ])
SETS <- c(cnt$set, if (!is.null(extra)) extra$set); NS <- length(SETS)
if (!is.null(extra)) log_msg("sets significant only in the added blocks: ", paste(extra$set, collapse = ", "))
log_msg("sets significant somewhere: ", NS, " of ", length(unique(G$set)))

# ---- columns: the cell types tested in each cohort (lung_order() and BL_ORDER of labels.R)
CTC <- unique(G[, c("cohort", "cell_type")]); CTC$blood <- TIS[CTC$cohort] == "blood"
lung_ct <- sort(unique(CTC$cell_type[!CTC$blood]))
LL <- data.frame(label = lung_order(lung_ct))
stopifnot(all(CTC$cell_type[CTC$blood] %in% BL_ORDER))
CTC$rank <- ifelse(CTC$blood, 1000 + match(CTC$cell_type, BL_ORDER), match(CTC$cell_type, LL$label))

# ---- geometry (mm): A4 landscape, 267 x 180 mm of drawing area per page; the row labels' width measured with the font; column labels at 45 degrees need columns at least
# TW_MIN wide so that neighbouring 6 pt labels do not touch (column pitch x sin 45 >= the label's line height)
RN_MM <- max(mmw(pw_label(SETS))) + 1.5
PAGE_W <- 267; PAGE_H <- 180; PAPER_W <- 297; PAPER_H <- 210
PANEL_W <- PAGE_W - RN_MM - 4 - 3             # plot margins and a little room for the last column label
TW_MIN <- 2.85
TH <- as.numeric(Sys.getenv("PW_TILE_H", "2.4"))   # tile height (mm), one 6 pt label per row

# ---- blocks in rows: the cohorts in order (tissue, comparison, cohort_order()), cut into the fewest rows of blocks whose
# columns are at least TW_MIN wide; among those cuts, the fewest inside a group (tissue and comparison), then the narrowest widest
# row. Within a row, a small gap between cohorts and a wider one between groups.
GAP_C <- 0.8; GAP_G <- 2.2
H$ncol <- vapply(H$cohort, function(c) sum(CTC$cohort == c), 0)
roww <- function(d) sum(d$ncol) + sum(ifelse(d$grp[-1] != d$grp[-nrow(d)], GAP_G, GAP_C))
# pages: whole groups packed in order onto a page while they fit; a group too wide for one page gets
# pages of its own, cut into the fewest contiguous parts that fit, then the most even widest part; a page never mixes a split
# group with another group
H$row <- NA_integer_; NR <- 0; cur <- integer(0)
for (g in unique(H$grp)) {
  idx <- which(H$grp == g)
  if (roww(H[idx, ]) * TW_MIN <= PANEL_W) {
    if (length(cur) && roww(H[c(cur, idx), ]) * TW_MIN <= PANEL_W) { cur <- c(cur, idx) } else { NR <- NR + 1; cur <- idx }
    H$row[idx] <- NR
  } else {
    cur <- integer(0); best <- NULL
    for (k in 2:length(idx)) {
      for (cuts in combn(length(idx) - 1, k - 1, simplify = FALSE)) {
        r <- findInterval(seq_along(idx) - 1, cuts) + 1; w <- max(vapply(1:k, function(i) roww(H[idx[r == i], ]), 0))
        if (w * TW_MIN <= PANEL_W && (is.null(best) || w < best$w)) best <- list(r = r, w = w)
      }
      if (!is.null(best)) break
    }
    stopifnot(!is.null(best)); H$row[idx] <- NR + best$r; NR <- NR + max(best$r)
  }
}
best <- list(w = max(vapply(1:NR, function(i) roww(H[H$row == i, ]), 0)),
             inside = sum(H$grp[-1] == H$grp[-nrow(H)] & H$row[-1] != H$row[-nrow(H)]))
COLS <- do.call(rbind, lapply(1:NR, function(i) {
  d <- H[H$row == i, ]; x <- 0; out <- list()
  for (j in seq_len(nrow(d))) {
    if (j > 1) x <- x + if (d$grp[j] != d$grp[j - 1]) GAP_G else GAP_C
    ct <- CTC[CTC$cohort == d$cohort[j], ]; ct <- ct[order(ct$rank), ]
    out[[j]] <- data.frame(row = i, cohort = d$cohort[j], grp = d$grp[j], cell_type = ct$cell_type, x = x + seq_len(nrow(ct)))
    x <- x + nrow(ct)
  }
  do.call(rbind, out) }))
XMAX <- max(COLS$x)
TW <- PANEL_W / XMAX                        # tile width (mm)
log_msg("rows of blocks: ", NR, ", widest ", round(best$w, 1), " columns, ", best$inside, " groups split; tile ", round(TW, 2), " x ", TH, " mm")
u <- function(mm) mm / TH                   # mm to y units
NAME_H <- u(4.6); GAP_S <- u(0.6); BR1 <- u(2.4)   # the blocks' names (one or two lines) above the tiles, then the headings

# ---- NES scale: vik's blue half for negative, orange half for positive, without the pale middle (figure_style.R constants)
NES_LIM <- min(3, ceiling(max(abs(S$score)) * 2) / 2)
NES_RAMP <- c(COL_DATA, COL_AUDIT_MAIN, COL_AUDIT_ELSEWHERE, COL_SAME_NS, COL_OPPOSITE_NS, COL_BAL, COL_BLOOD)   # vik 0.1, 0.2, 0.35, light blue, light orange, 0.7, 0.9
NES_POS <- c(0, 0.125, 0.3125, 0.5 - 1e-6, 0.5 + 1e-6, 0.75, 1)                                                     # light blue at -0, light orange at +0

row_plot <- function(i) {
  C <- COLS[COLS$row == i, ]
  XM <- max(C$x); TW <- PANEL_W / XM          # each page's blocks fill the drawing width (the tile width differs between pages)
  T <- merge(C, G[G$sig & G$set %in% SETS, c("cohort", "cell_type", "set", "score")], by = c("cohort", "cell_type"))
  T$y <- NS + 1 - match(T$set, SETS); T$f <- pmax(-NES_LIM, pmin(NES_LIM, T$score))
  B <- do.call(rbind, lapply(split(C, C$cohort), function(d) data.frame(cohort = d$cohort[1], x0 = min(d$x) - 0.5, x1 = max(d$x) + 0.5)))
  B$lab <- COHORT_LABEL[B$cohort]
  wide <- mmw(B$lab, FS, "bold") + 1 > (B$x1 - B$x0) * TW            # a name wider than its block goes on two lines
  B$lab[wide] <- sub(" ", "\n", B$lab[wide])
  y0 <- NS + 0.5 + GAP_S; y1 <- y0 + NAME_H
  # tissue and group headings: brackets over each group's and each tissue's blocks, y in mm above the
  # names' area through yu()
  R <- brackets(data.frame(x = C$x, grp = C$grp, group = U$group[match(C$cohort, U$cohort)], tissue = TIS[C$cohort]), TW)
  Y <- bracket_y(BR1 * TH, R$n1, R$n2); yu <- function(mm) y1 + u(mm)
  ggplot() +
    geom_tile(data = T, aes(x, y, fill = f), width = 1, height = 1, colour = TILE_GAP, linewidth = TILE_GAP_LW) +
    geom_rect(data = B, aes(xmin = x0, xmax = x1, ymin = 0.5, ymax = NS + 0.5), fill = NA, colour = COL_INK, linewidth = FRAME_LW) +
    geom_text(data = B, aes(x = (x0 + x1) / 2, y = (y0 + y1) / 2, label = lab), colour = COL_INK, fontface = "bold", size = FS / .pt,
              family = FONT_FAMILY, lineheight = 0.85) +
    bracket_layers(R, Y, yu) +
    scale_fill_gradientn(colours = NES_RAMP, values = NES_POS, limits = c(-NES_LIM, NES_LIM), breaks = seq(-NES_LIM, NES_LIM, 1),
                         name = "NES", oob = scales::squish, guide = guide_colourbar(title.position = "left", title.vjust = 0.85, display = "rectangles")) +  # vector colour bar
    scale_x_continuous(breaks = C$x, labels = display(C$cell_type)) +
    scale_y_continuous(breaks = seq_len(NS), labels = rev(pw_label(SETS))) +
    coord_cartesian(xlim = c(0.5, XM + 0.5), ylim = c(0.5, yu(Y[["top"]])), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) + theme_nature() +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = FS),
          axis.text.x = element_text(size = FS, angle = 45, hjust = 1, vjust = 1), plot.margin = margin(1, 2, 3, 2),
          legend.position = "bottom", legend.justification = "left", legend.key.height = HEAT_KEY, legend.key.width = unit(12, "mm"),
          legend.title = element_text(size = FS), legend.text = element_text(size = FS))
}
# one page per row of blocks, each placed at the top left of the drawing area; the same tile height on every page and each
# page's tiles as wide as fills the drawing width
FIG_FILE <- file.path(OUTF, "FigS_pathways.pdf")
pages <- lapply(1:NR, function(i) {
  p <- row_plot(i); h <- (p$coordinates$limits$y[2] - 0.5) * TH
  g <- patchwork::patchworkGrob(wrap_plots(p) + plot_layout(widths = unit(PANEL_W, "mm"), heights = unit(h, "mm")))
  w_mm <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)); h_mm <- sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
  log_msg("page ", i, ": ", paste(H$cohort[H$row == i], collapse = ", "), " | ", round(w_mm, 1), " x ", round(h_mm, 1), " mm")
  stopifnot(w_mm <= PAGE_W + 0.5, h_mm <= PAGE_H + 0.5)
  list(g = g, w = w_mm, h = h_mm) })
grDevices::cairo_pdf(FIG_FILE, width = PAPER_W / 25.4, height = PAPER_H / 25.4, onefile = TRUE, family = FONT_FAMILY, bg = "white")
for (pg in pages) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(x = unit((PAPER_W - PAGE_W) / 2, "mm"), y = unit(PAPER_H - (PAPER_H - PAGE_H) / 2, "mm"),
                                    width = unit(pg$w, "mm"), height = unit(pg$h, "mm"), just = c("left", "top")))
  grid::grid.draw(pg$g); grid::popViewport()
}
invisible(grDevices::dev.off())
log_msg("  Saved: ", FIG_FILE, " (", NR, " pages)")

# ---- counts for the report
LONG <- cmp_label_long(CMP)   # the table lists two Zhang 2025 comparisons with no group heading
SC <- do.call(rbind, lapply(H$cohort[H$cohort %in% CMP$comparison], function(c) data.frame(cohort = c, label = LONG[[c]], tissue = TIS[[c]],
  cell_types = sum(CTC$cohort == c), sig_pairs = sum(G$sig & G$cohort == c), sig_up = sum(G$sig & G$cohort == c & G$score > 0),
  sig_down = sum(G$sig & G$cohort == c & G$score < 0))))
write.table(SC, file.path(PW, "summary_comparisons.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cnt$label <- pw_label(cnt$set)
write.table(cnt[, c("set", "label", "n_coh", "n_pos", "n_neg", "n_tiles")], file.path(PW, "summary_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("summaries written to ", PW)

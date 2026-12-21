################################################################################
# Shared code of the figures of comparisons by group: the column slots of the comparisons and their summaries (a group's
# meta-analysis or combined fit), their labels, frames and the tissue and group headings on bracket lines, the arrangement of
# the COPD vs control panel (A) and the control vs control panel (B) with one column width in fig4_genes.R, fig5_composition.R
# and fig6_gene_sets.R, the composition dot plot, the gene set calls, legends and placement.
# Sourced after functions.R, figure_style.R and labels.R, after the calling script sets FS and TIS_DIR and defines rd().
################################################################################
COMP_RAMP <- c(COL_DATA, COL_AUDIT_MAIN, COL_AUDIT_ELSEWHERE, COL_SAME_NS, COL_OPPOSITE_NS, COL_BAL, COL_BLOOD)   # vik 0.1, 0.2, 0.35, light blue | light orange, 0.7, 0.9
COMP_POS <- c(0, 0.125, 0.3125, 0.5 - 1e-6, 0.5 + 1e-6, 0.75, 1)
DIR_COLOURS <- c(Up = COL_BLOOD, Down = COL_DATA, Both = COL_MIXED, None = COL_NOT_TESTABLE)
# the control vs control comparisons (source effect; panel B) as a group of their own, with its label
CTRL <- c("Villasenor2023_ctrl", "Zhang2025_ua_dnaz")
CTRL_GROUP <- "controls_resection_vs_organ_donor"
GROUP_WORD[[CTRL_GROUP]] <- "Resection control vs organ donor control"
# BAL and blood as "<source> vs <source>", like "Resection vs resection"
GROUP_WORD[["bronchoscopy"]] <- "Bronchoscopy vs bronchoscopy"
GROUP_WORD[["venipuncture"]] <- "Venipuncture vs venipuncture"
# the groups' summaries: parenchyma's two groups and blood's Venipuncture vs venipuncture; the tissue of each meta-analysis
# (step 06 writes it under that tissue)
COMBINED <- c(explant_vs_organ_donor = "combined_explant_vs_organ_donor", resection_vs_resection = "combined_resection_vs_resection",
              venipuncture = "combined_venipuncture")
META <- c(explant_vs_organ_donor = "meta_explant_vs_organ_donor", resection_vs_resection = "meta_resection_vs_resection",
          venipuncture = "meta_venipuncture")
META_TISSUE <- c(explant_vs_organ_donor = "parenchyma", resection_vs_resection = "parenchyma", venipuncture = "blood")
# the control vs control group's summaries (step 06 and step 10 group "source_effect"; panel B)
CTRL_STEP_GROUP <- "source_effect"
CTRL_META <- "meta_source_effect"; CTRL_COMBINED <- "combined_source_effect"
SEP_LW <- 0.2   # thin black line before a group's meta-analysis or combined column

# ---- column slots: one per comparison, then a group's summary ("meta": its meta-analysis, "combined": its combined composition
# fit) at the end of the group; a gap between groups and a wider one between tissues. Labels from cmp_label() of labels.R.
G_IN <- 0.7; G_TIS <- 1.2   # gaps between groups and between tissues, in columns (widened where two group headings would touch)
COL_W <- 4.35; LEFT_MM <- 41   # column width and panel A's left edge (mm), see two_panels()
HEAD_PAD <- 1                 # least distance between neighbouring headings (mm)
CMP_TSV <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#")
# a group heading: one line when it fits over its bracket, otherwise two lines broken after a comma or else after "vs" ("Organ
# donor vs" / "organ donor"), centred on its columns and wider than them if need be; head_w() its width in mm
group_heading <- function(lab, span_mm) { if (mmw(lab, FS) <= span_mm) return(lab)
  i <- regexpr(",", lab, fixed = TRUE)
  if (i > 0) return(paste0(substr(lab, 1, i), "\n", trimws(substring(lab, i + 1))))
  if (grepl(" vs ", lab, fixed = TRUE)) sub(" vs ", " vs\n", lab, fixed = TRUE) else lab }
head_w <- function(lab, face = "plain") max(mmw(strsplit(lab, "\n", fixed = TRUE)[[1]], FS, face))
slot_x <- function(S) { n <- nrow(S); S$grp <- paste(S$tissue, S$group)
  S$x <- seq_len(n) + cumsum(c(0, ifelse(S$tissue[-1] != S$tissue[-n], G_TIS, ifelse(S$grp[-1] != S$grp[-n], G_IN, 0))))
  # a gap between groups widened only as much as their headings need to stay HEAD_PAD apart
  G <- unique(S$grp); hw <- function(d) head_w(group_heading(GROUP_WORD[[d$group[1]]], (max(d$x) - min(d$x) + 0.8) * COL_W))
  if (length(G) > 1) for (k in 2:length(G)) { a <- S[S$grp == G[k - 1], ]; b <- S[S$grp == G[k], ]
    need <- (hw(a) + hw(b)) / 2 + HEAD_PAD; have <- ((min(b$x) + max(b$x)) - (min(a$x) + max(a$x))) / 2 * COL_W
    if (need > have) S$x[S$grp %in% G[k:length(G)]] <- S$x[S$grp %in% G[k:length(G)]] + (need - have) / COL_W }
  stopifnot(all(S$id[S$kind == "comparison"] %in% CMP_TSV$comparison))
  S$label <- ifelse(S$kind == "comparison", cmp_label(CMP_TSV)[S$id], ifelse(S$kind == "meta", "Meta-analysis", "Combined")); S }
# the main comparisons (CMP in drawing order) with their groups' summaries of the given kind
group_slots <- function(CMP, summary) slot_x(do.call(rbind, lapply(split(CMP, factor(paste(CMP$tissue, CMP$group), levels = unique(paste(CMP$tissue, CMP$group)))), function(d) {
  g <- d$group[1]; ids <- if (summary == "meta") META else COMBINED
  r <- data.frame(id = d$comparison, kind = "comparison", tissue = d$tissue, group = g)
  if (g %in% names(ids)) r <- rbind(r, data.frame(id = ids[[g]], kind = summary, tissue = d$tissue[1], group = g))
  r })))
# the control vs control comparisons, with the group's summary of the given kind at the end ("meta" or "combined") or none
ctrl_slots <- function(summary = NULL) {
  cc <- CMP_TSV[match(CTRL, CMP_TSV$comparison), ]; stopifnot(!anyNA(cc$comparison), all(cc$role == "source_effect"), all(cc$tissue == "parenchyma"))
  r <- data.frame(id = CTRL, kind = "comparison", tissue = "parenchyma", group = CTRL_GROUP)
  if (!is.null(summary)) r <- rbind(r, data.frame(id = if (summary == "meta") CTRL_META else CTRL_COMBINED, kind = summary, tissue = "parenchyma", group = CTRL_GROUP))
  slot_x(r) }
# frames: one per group around all its columns; a thin black line before a summary that follows comparisons
frames <- function(S) do.call(rbind, lapply(split(S, factor(S$grp, levels = unique(S$grp))), function(d) data.frame(x0 = min(d$x) - 0.5, x1 = max(d$x) + 0.5)))
seps <- function(S) { k <- which(S$kind != "comparison"); k <- k[k > 1]; k <- k[S$grp[k - 1] == S$grp[k]]; S$x[k] - 0.5 }

# ---- tissue and group headings above the columns: a bracket line per group with its label above, then a bracket
# line per tissue with its label in bold; a group label follows group_heading(), a tissue label wraps to the width of its bracket
# and the gap beside it; w the label's width (mm)
LHF <- FS * 1.05 / .pt   # line height of a heading (mm)
wrap_mm <- function(lab, avail, face = "plain") { if (mmw(lab, FS, face) <= avail) return(lab)
  w <- strsplit(lab, " ")[[1]]; L <- w[1]
  for (k in w[-1]) { cand <- paste(L[length(L)], k); if (mmw(cand, FS, face) <= avail) L[length(L)] <- cand else L <- c(L, k) }
  paste(L, collapse = "\n") }
brackets <- function(S, TW) {
  span <- function(key, pad, v) do.call(rbind, lapply(split(S, factor(key, levels = unique(key))), function(d)
    data.frame(x0 = min(d$x) - pad, x1 = max(d$x) + pad, v = d[[v]][1])))
  L1 <- span(S$grp, 0.4, "group"); L2 <- span(S$tissue, 0.45, "tissue")
  L1$lab <- vapply(seq_len(nrow(L1)), function(i) group_heading(GROUP_WORD[[L1$v[i]]], (L1$x1[i] - L1$x0[i]) * TW), "")
  L2$lab <- vapply(seq_len(nrow(L2)), function(i) wrap_mm(TISSUE_WORD[[L2$v[i]]], (L2$x1[i] - L2$x0[i] + G_IN) * TW, "bold"), "")
  L1$w <- vapply(L1$lab, head_w, 0); L2$w <- vapply(L2$lab, head_w, 0, face = "bold")
  for (L in list(L1, L2)) if (nrow(L) > 1) { cx <- (L$x0 + L$x1) / 2 * TW; k <- seq_len(nrow(L) - 1)
    if (any(cx[k + 1] - cx[k] < (L$w[k] + L$w[k + 1]) / 2 + 0.3)) log_msg("WARNING: headings touch: ", paste(L$lab[c(k, k + 1)], collapse = " | ")) }
  nl <- function(v) max(lengths(strsplit(v, "\n")))
  list(L1 = L1, L2 = L2, n1 = nl(L1$lab), n2 = nl(L2$lab)) }
# heights (mm above Y1, the group bracket line): the tissue bracket line Y2 and the top, for n1 and n2 lines of labels
bracket_y <- function(Y1, n1, n2) { Y2 <- Y1 + 0.8 + n1 * LHF + 1.8; c(Y1 = Y1, Y2 = Y2, top = Y2 + 0.8 + n2 * LHF + 0.6) }
bracket_layers <- function(B, Y, yu = identity) list(
  geom_segment(data = B$L1, aes(x = x0, xend = x1, y = yu(Y[["Y1"]]), yend = yu(Y[["Y1"]])), linewidth = FRAME_LW, colour = COL_INK, inherit.aes = FALSE),
  geom_text(data = B$L1, aes(x = (x0 + x1) / 2, y = yu(Y[["Y1"]] + 0.8), label = lab), vjust = 0, size = FS / .pt, family = FONT_FAMILY, lineheight = 0.9, inherit.aes = FALSE),
  geom_segment(data = B$L2, aes(x = x0, xend = x1, y = yu(Y[["Y2"]]), yend = yu(Y[["Y2"]])), linewidth = FRAME_LW, colour = COL_INK, inherit.aes = FALSE),
  geom_text(data = B$L2, aes(x = (x0 + x1) / 2, y = yu(Y[["Y2"]] + 0.8), label = lab), vjust = 0, size = FS / .pt, family = FONT_FAMILY,
            fontface = "bold", lineheight = 0.9, inherit.aes = FALSE))
# how far the headings reach beyond a panel's x range XL, left and right (mm)
overhang <- function(R, XL, TW = COL_W) { L <- rbind(R$L1[, c("x0", "x1", "w")], R$L2[, c("x0", "x1", "w")]); cx <- (L$x0 + L$x1) / 2 * TW
  c(left = max(0, XL[1] * TW - (cx - L$w / 2)), right = max(0, cx + L$w / 2 - XL[2] * TW)) }
# a headings-only plot (y in mm, the group bracket line 0.4 mm above its bottom), as wide as the panel under it
header_plot <- function(B, XL, n1, n2) { Y <- bracket_y(0.4, n1, n2)
  list(p = ggplot() + bracket_layers(B, Y) + scale_x_continuous(breaks = NULL) + scale_y_continuous(breaks = NULL) +
         coord_cartesian(xlim = XL, ylim = c(0, Y[["top"]]), expand = FALSE, clip = "off") + labs(x = NULL, y = NULL) + theme_nature(),
       h = Y[["top"]]) }

LEG_THEME <- theme(legend.position = "bottom", legend.justification = "left", legend.direction = "horizontal", legend.box = "horizontal",
  legend.box.just = "top", legend.key.height = HEAT_KEY, legend.key.width = HEAT_KEY, legend.title = element_text(size = FS),
  legend.text = element_text(size = FS), legend.margin = margin(0, 0, 0, 0), legend.spacing.x = unit(2, "mm"), legend.spacing.y = unit(0.5, "mm"))
legend_of <- function(p, ...) { g <- ggplotGrob(p + LEG_THEME + theme(...)); i <- grep("^guide-box", g$layout$name)
  i <- i[!vapply(g$grobs[i], inherits, TRUE, "zeroGrob")]; g$grobs[[i[1]]] }

# ---- composition (step 10) with step 10's reference rule: every fit of COLS with its state per cell type
composition_fits <- function(tissues) unique(unlist(lapply(tissues, function(t)
  rd(file.path(TIS_DIR, t, "02_integration", "10_composition", "composition.tsv"))$fit)))
composition_states <- function(COLS, tissues, tag = "Fig 5A") {
  CP <- do.call(rbind, lapply(tissues, function(t) { x <- rd(file.path(TIS_DIR, t, "02_integration", "10_composition", "composition.tsv")); x$tissue <- t; x }))
  CP <- CP[CP$fit %in% COLS$id, ]; stopifnot(setequal(unique(CP$fit), COLS$id))
  CP$lfc <- as.numeric(CP[["log2-fold change"]]); CP$credible <- CP$credible == "yes"
  NOT_USABLE <- unique(CP$fit[CP$usable != "yes"])   # a fit with no converged attempt draws nothing
  log_msg(tag, ": fits not usable: ", if (length(NOT_USABLE)) paste(NOT_USABLE, collapse = ", ") else "none")
  CP$credible <- CP$credible & CP$usable == "yes"
  RS <- lapply(c("parenchyma", "blood"), function(t) rd(file.path(TIS_DIR, t, "02_integration", "10_composition_references", "reference_sensitivity.tsv")))
  RS <- do.call(rbind, lapply(RS, `[`, Reduce(intersect, lapply(RS, names))))   # step 10 in parenchyma and blood
  key <- function(x) paste(x$fit, x$cell_type)
  CP$refit <- CP$fit %in% RS$fit
  CP$all_refs <- key(CP) %in% key(RS[RS$all_references == "yes", ])
  CP$state <- ifelse(!CP$credible, "none", ifelse(CP$refit, ifelse(CP$all_refs, "every reference", "dropped"), "provisional"))
  DROPPED <- CP[CP$state == "dropped", ]
  log_msg(tag, ": refitted by step 10: ", paste(sort(unique(CP$fit[CP$refit])), collapse = ", "), "; dropped (credible, not with every reference): ",
          if (nrow(DROPPED)) paste0(DROPPED$fit, " ", DROPPED$cell_type, " (", RS$credible_with[match(key(DROPPED), key(RS))], ")", collapse = "; ") else "none")
  CP }

# rows of the composition dot plots: the cell types with an effect drawn, lung in lung_order(), then blood after a gap
comp_rows <- function(D) {
  lung_r <- lung_order(unique(D$cell_type[D$tissue != "blood"]))
  blood_r <- BL_ORDER[BL_ORDER %in% setdiff(unique(D$cell_type[D$tissue == "blood"]), lung_r)]
  R <- data.frame(cell_type = c(lung_r, blood_r), block = c(rep("lung", length(lung_r)), rep("blood", length(blood_r))))
  R$y <- -(seq_len(nrow(R)) + ifelse(R$block == "blood", 0.5, 0)); R }

# the composition dot plot: D the effects drawn (state "every reference" or "provisional") with their column x;
# rows ROWS (comp_rows()); columns S (slots, labelled at 45 degrees under the panel); a dot per effect coloured by direction and
# sized by |log2FC| (area proportional, a floor so the smallest stay visible); XL the x range; frames and summary lines from S;
# lim the |log2FC| of the largest dot (one scale for A and B)
dot_plot <- function(D, ROWS, S, XL, lim, row_labels = TRUE, tag = "Fig 5A") {
  D$y <- ROWS$y[match(D$cell_type, ROWS$cell_type)]; stopifnot(!anyNA(D$x), !anyNA(D$y))
  D$dir <- factor(ifelse(D$lfc > 0, "Up", "Down"), levels = c("Up", "Down"))
  MAXS <- 3.2; MINS <- 0.9
  sz <- function(v) pmax(MINS, MAXS * sqrt(pmin(abs(v), lim) / lim))
  D$s <- sz(D$lfc); FLOOR <- lim * (MINS / MAXS)^2
  BRK <- c(0.25, 0.5, 1, 2)[c(0.25, 0.5, 1, 2) <= lim]
  log_msg(tag, ": dot floor at |log2FC| < ", round(FLOOR, 3), " (", sum(abs(D$lfc) < FLOOR), " dots)")
  yr <- range(ROWS$y) + c(-0.5, 0.5)
  ggplot(D, aes(x, y)) +
    geom_hline(yintercept = ROWS$y, colour = COL_GRID, linewidth = 0.25) +
    geom_rect(data = frames(S), aes(xmin = x0, xmax = x1, ymin = yr[1], ymax = yr[2]), fill = NA, colour = COL_INK, linewidth = FRAME_LW, inherit.aes = FALSE) +
    geom_segment(data = data.frame(x = seps(S)), aes(x = x, xend = x, y = yr[1], yend = yr[2]), linewidth = SEP_LW, colour = COL_INK, inherit.aes = FALSE) +
    geom_point(data = D[D$state == "every reference", ], aes(size = s, fill = dir, colour = dir), shape = 21, stroke = 0.1) +
    geom_point(data = D[D$state == "provisional", ], aes(size = s, colour = dir), shape = 21, fill = COL_PAPER, stroke = 0.6) +
    geom_point(data = data.frame(x = D$x[1], y = D$y[1], k = factor(c("Every reference", "Provisional"), levels = c("Every reference", "Provisional"))),
               aes(x, y, shape = k), size = 0, stroke = 0, alpha = 0, inherit.aes = FALSE) +
    scale_fill_manual(values = DIR_COLOURS[c("Up", "Down")], drop = FALSE, name = NULL) +
    scale_colour_manual(values = DIR_COLOURS[c("Up", "Down")], guide = "none") +
    scale_size_identity(guide = "legend", breaks = sz(BRK), labels = format(BRK), name = "|Log2FC|") +
    scale_shape_manual(values = c("Every reference" = 21, "Provisional" = 21), name = NULL) +
    guides(fill = guide_legend(order = 2, override.aes = list(size = 2.4, shape = 21, colour = unname(DIR_COLOURS[c("Up", "Down")]), stroke = 0.1)),
           size = guide_legend(order = 3, override.aes = list(shape = 21, fill = COL_MUTED, colour = COL_MUTED, stroke = 0.1)),
           shape = if (!any(D$state == "provisional")) "none" else guide_legend(order = 4, override.aes = list(size = 2.4, alpha = 1, fill = c(COL_MUTED, COL_PAPER), colour = COL_MUTED, stroke = c(0.1, 0.6)))) +
    scale_x_continuous(breaks = S$x, labels = S$label) +
    scale_y_continuous(breaks = if (row_labels) ROWS$y else NULL, labels = if (row_labels) display(ROWS$cell_type) else NULL, expand = c(0, 0)) +
    coord_cartesian(xlim = XL, ylim = yr, expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) + theme_nature() +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(), axis.text.y = element_text(size = FS), axis.text.x = col_label_text(FS)) }

# ---- gene set calls (step 07): per column id and Hallmark set, the call (up when significant up, BH < 0.05, in at least one DE
# cell type and down in none; down the reverse; both; none)
set_calls <- function(ids, tissues) {
  GS <- do.call(rbind, lapply(tissues, function(t) rd(gzfile(file.path(TIS_DIR, t, "02_integration", "07_gene_sets", "gsea.tsv.gz")))))
  GS$id <- ifelse(GS$unit_type == "meta-analysis", paste0("meta_", GS$unit), GS$unit)
  GS <- GS[(GS$unit_type == "comparison" | (GS$unit_type == "meta-analysis" & GS$unit %in% c(names(META), CTRL_STEP_GROUP))) & GS$id %in% ids &
           is.finite(GS$padj) & is.finite(GS$nes), ]
  stopifnot(setequal(unique(GS$id), ids))
  GS$sig <- GS$padj < 0.05
  do.call(rbind, lapply(split(GS, list(GS$id, GS$set), drop = TRUE), function(d) {
    u <- sum(d$sig & d$nes > 0); w <- sum(d$sig & d$nes < 0)
    data.frame(comparison = d$id[1], set = d$set[1], tested = nrow(d), up = u, down = w,
               call = if (u > 0 && w == 0) "Up" else if (w > 0 && u == 0) "Down" else if (u > 0 && w > 0) "Both" else "None") })) }
# set order: by agreement across the main comparisons (|up - down| descending, then the comparisons split between directions
# ascending, then name)
set_order <- function(K, main_ids) {
  SO <- do.call(rbind, lapply(split(K[K$comparison %in% main_ids, ], K$set[K$comparison %in% main_ids]), function(d)
    data.frame(set = d$set[1], up = sum(d$call == "Up"), down = sum(d$call == "Down"), both = sum(d$call == "Both"), none = sum(d$call == "None"))))
  SO$net <- abs(SO$up - SO$down); SO$discordant <- pmin(SO$up, SO$down) + SO$both
  SO[order(-SO$net, SO$discordant, SO$set), ] }

# ---- placement: panels fixed in mm, drawn with grid on one page
size <- function(g) c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)), h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
lsz <- function(g) c(w = grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE), h = grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE))
place <- function(g, x, ytop, w, h) { grid::pushViewport(grid::viewport(x = unit(x, "mm"), y = unit(ytop, "mm"), width = unit(w, "mm"),
  height = unit(h, "mm"), just = c("left", "top"))); grid::grid.draw(g); grid::popViewport() }
tagg <- function(l, x, y) grid::grid.text(l, x = unit(x, "mm"), y = unit(y, "mm"), just = c("left", "top"),
                                          gp = grid::gpar(fontsize = BASE_SIZE + 1, fontface = "bold", fontfamily = FONT_FAMILY))
# panel edges of an assembled patchwork grob (mm from the left and from the top): column l's left edge, row t's top edge
grob_left <- function(g, l) if (l <= 1) 0 else sum(grid::convertWidth(g$widths[seq_len(l - 1)], "mm", valueOnly = TRUE))
grob_top <- function(g, t) if (t <= 1) 0 else sum(grid::convertHeight(g$heights[seq_len(t - 1)], "mm", valueOnly = TRUE))
panels_of <- function(g) { L <- g$layout[grepl("^panel", g$layout$name), ]; L[order(L$t, L$l), ] }

# ---- one arrangement for the three figures: the COPD vs control panel (A) at the left, the control vs control panel (B) at the
# right on the same rows; COL_W mm per column and panel A's left edge at LEFT_MM in every figure (room for the widest row
# labels), so the columns of the three figures line up; the spare width goes to the gap between A and B, so B ends at the page's
# right edge; tags A and B at the top; the figure's own legends in one row under the panels.
# rows: list of list(a = plot, b = plot, top = top margin in mm); heights: panel heights (mm); nA, nB: columns of A and B
# ohA, ohB: overhang() of A's and B's headings; the gap between A and B and B's right margin leave room for them
two_panels <- function(rows, heights, nA, nB, ohA = c(left = 0, right = 0), ohB = c(left = 0, right = 0), W = 180) {
  g_min <- max(3, ohA[["right"]] + ohB[["left"]] + HEAD_PAD - 1); rmar <- max(3, ohB[["right"]] + 0.5)
  mk <- function(gap, lpad) { ps <- list()
    for (r in rows) ps <- c(ps, list(r$a + theme(plot.margin = margin(r$top, 1, 1, 1 + lpad, "mm")), r$b + theme(plot.margin = margin(r$top, rmar, 1, gap, "mm"))))
    Reduce(`+`, ps) + plot_layout(ncol = 2, widths = unit(c(nA, nB) * COL_W, "mm"), heights = unit(heights, "mm")) }
  g0 <- patchwork::patchworkGrob(mk(g_min, 0)); left0 <- grob_left(g0, min(panels_of(g0)$l))
  if (left0 > LEFT_MM + 0.05) log_msg("WARNING: the row labels need ", round(left0, 1), " mm, more than LEFT_MM = ", LEFT_MM)
  lpad <- max(0, LEFT_MM - left0)
  w1 <- size(patchwork::patchworkGrob(mk(g_min, lpad)))[["w"]]
  if (w1 > W + 0.5) log_msg("WARNING: ", round(w1, 1), " mm wide at COL_W = ", COL_W, " mm, more than ", W)
  gap <- g_min + max(0, W - w1); g <- patchwork::patchworkGrob(mk(gap, lpad))
  log_msg("arrangement: row labels ", round(left0, 1), " mm, panel A from ", round(grob_left(g, min(panels_of(g)$l)), 1), " mm, gap between A and B ", round(gap, 1), " mm")
  list(g = g, s = size(g), gap = gap) }
draw_two <- function(FIG, T, legends, W = 180, leg_gap = 8) {
  ls <- lapply(legends, lsz); H <- T$s[["h"]] + 2 + max(vapply(ls, function(z) z[["h"]], 0)) + 1
  grDevices::cairo_pdf(FIG, width = W / 25.4, height = H / 25.4, family = FONT_FAMILY, bg = "white")
  grid::grid.newpage(); place(T$g, 0, H, T$s[["w"]], T$s[["h"]])
  x <- 3; for (i in seq_along(legends)) { place(legends[[i]], x, H - T$s[["h"]] - 2, ls[[i]][["w"]], ls[[i]][["h"]]); x <- x + ls[[i]][["w"]] + leg_gap }
  if (x - leg_gap > W) log_msg("WARNING: the legends are ", round(x - leg_gap), " mm wide")
  PL <- panels_of(T$g); tagg("A", 0.5, H - 0.5); tagg("B", grob_left(T$g, max(PL$l)) - 3, H - 0.5)
  invisible(grDevices::dev.off())
  log_msg("  Saved: ", FIG, " (", round(T$s[["w"]], 1), " x ", round(H, 1), " mm; gap between A and B ", round(T$gap, 1), " mm)")
  c(w = T$s[["w"]], h = H) }

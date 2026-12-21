#!/usr/bin/env Rscript
################################################################################
# fig3_atlas.R -- Figure 2B and C, the integrated data (steps 02 and 03); panel A is scripts/fig3_scheme.tex and scripts/fig3.tex
# joins the panels.
#   B  one UMAP per tissue (parenchyma, distal airway, BAL, blood), the same size, labelled cells only, coloured by cell
#      type with a number on each group and a numbered legend per tissue; a lung cell type has the same colour and number
#      in every lung tissue, blood has its own labels; colours are shades of their lineage's hue (HLCA level 2 for the lung)
#   C  the same UMAPs coloured by cohort, for the tissues with more than one cohort (parenchyma, blood)
# Layout: B a 2 x 2 grid (Parenchyma, Distal airway; BAL, Blood), the lung and blood keys in a column to its right, no taller
# than the grid; C in the grid's two columns at the same size, the cohort keys in the same column under their tissue names; the
# UMAP size solved so that grid and keys fill 180 mm; cluster numbers placed without overlaps (place_numbers()).
# UMAP panels have rasterised points in random drawing order (seed 42), axis lines and titles without ticks or numbers.
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/{atlas.h5ad (obsm X_umap, obs dataset),
#   03_annotation/cells_manual_annotation.tsv.gz}, data/references/hlca/hlca_hierarchy.tsv,
#   data/curated/cohorts.tsv, data/curated/study_search/screening.tsv, results/analysis_set.tsv
# Output: panels B and C, written to $FIG3BC_PDF (default a temporary file). With UMAP_PARENCHYMA_PDF set, only the parenchyma
#   UMAP without numbers, to that file
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(hdf5r); library(scattermore); library(ggrepel) })
CUR <- file.path(PROJECT_ROOT, "data", "curated")
TIS <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character(0), comment.char = cm)
LUNG <- c("parenchyma", "distal_airway", "bal")
FS <- BASE_SIZE - 1

# ---- cohorts: "first author year", the study that produced the cohort -----------------------------------------------------
CO <- rd(file.path(CUR, "cohorts.tsv"), "#")
COHORT_ORDER <- cohort_order(CO$cohort)   # tissue, then year and first author

# ---- cells: UMAP, cohort and label of every labelled cell ---------------------------------------------------------------------
read_tissue <- function(t) {
  f <- H5File$new(file.path(TIS, t, "02_integration", "atlas.h5ad"), "r"); on.exit(f$close_all())
  u <- f[["obsm/X_umap"]]$read(); o <- f[["obs"]]; id <- f[["obs/_index/values"]]$read()   # a nullable string array
  ds <- o[["dataset/categories"]]$read()[o[["dataset/codes"]]$read() + 1]
  lab <- data.table::fread(cmd = paste("zcat", shQuote(file.path(TIS, t, "02_integration", "03_annotation", "cells_manual_annotation.tsv.gz"))), sep = "\t", na.strings = NULL, header = FALSE, skip = 1,
                          col.names = c("cell", "manual_celltype_annotation", "cluster"))   # the header has an empty first name
  L <- setNames(lab$manual_celltype_annotation, lab$cell)
  d <- data.frame(tissue = t, cohort = ds, label = unname(L[id]), x = u[1, ], y = u[2, ])
  stopifnot(!anyNA(d$label))
  d[d$label != "", ]   # unlabelled: low-quality clusters
}
CELLS <- do.call(rbind, lapply(names(TISSUE_WORD), read_tissue))
set.seed(42); CELLS <- CELLS[sample(nrow(CELLS)), ]   # random drawing order
log_msg("Fig 3: ", nrow(CELLS), " labelled cells")

# ---- cell types, their order, numbers and colours ------------------------------------------------------------------------------
# lung: HLCA level 1 and 2 (and 3 for the order within); labels outside the HLCA placed by hand
OUTSIDE <- rbind(Neutrophils = c("Immune", "Myeloid", "Neutrophils"), "Schwann cells" = c("Stroma", "Other stroma", "Schwann cells"),
                 Chondrocytes = c("Stroma", "Other stroma", "Chondrocytes"))
LUNG_LIN <- c("Airway epithelium" = "#1B9E77", "Submucosal Gland" = "#66A61E", "Alveolar epithelium" = "#17BECF",
              "Blood vessels" = "#D62728", "Lymphatic EC" = "#E377C2", "Fibroblast lineage" = "#8C564B", "Smooth muscle" = "#BCBD22",
              "Mesothelium" = "#E6AB02", "Other stroma" = "#7F7F7F", "Macrophages" = "#1F4E9A", "Monocytes" = "#6A3D9A",
              "Dendritic cells" = "#C51B7D", "Mast cells" = "#B15928", "Neutrophils" = "#A6A6A6",
              "T cell lineage" = "#FF7F00", "Innate lymphoid cell NK" = "#FDBF6F", "B cell lineage" = "#08306B")
lung_labels <- sort(unique(CELLS$label[CELLS$tissue %in% LUNG]))
LL <- t(vapply(lung_labels, function(x) if (x %in% rownames(OUTSIDE)) OUTSIDE[x, ] else hl(x), character(3))); colnames(LL) <- c("l1", "l2", "l3")
stopifnot(!anyNA(LL))
LL <- data.frame(label = lung_labels, LL)
LL$lineage <- ifelse(LL$l2 %in% c("Myeloid", "Lymphoid"), ifelse(LL$l3 %in% c("Dendritic cells", "Monocytes", "Macrophages", "Mast cells", "Neutrophils",
                     "T cell lineage", "Innate lymphoid cell NK", "B cell lineage"), LL$l3, NA), LL$l2)
stopifnot(all(LL$lineage %in% names(LUNG_LIN)))
LL <- LL[order(match(LL$l1, c("Epithelial", "Endothelial", "Stroma", "Immune")), match(LL$lineage, names(LUNG_LIN)), LL$l3, LL$label), ]
# blood: Immune_All_Low labels in lineages with one colour each
BLOOD_LIN <- c("CD4 T" = "#E41A1C", "CD8 T" = "#FF7F00", "Unconventional T" = "#FDBF6F", "NK cells" = "#4DAF4A", "B cells" = "#377EB8",
               "Monocytes" = "#A65628", "DCs" = "#F781BF", "Granulocytes" = "#984EA3", "Progenitor" = "#999999", "Platelets" = "#666666")
BL <- c("Tcm/Naive helper T cells" = "CD4 T", "Regulatory T cells" = "CD4 T", "T cells" = "CD4 T", "Cycling T cells" = "CD4 T",
        "Tcm/Naive cytotoxic T cells" = "CD8 T", "Tem/Trm cytotoxic T cells" = "CD8 T", "Tem/Temra cytotoxic T cells" = "CD8 T",
        "Cytotoxic T cells" = "CD8 T", "MAIT cells" = "Unconventional T", "gamma-delta T cells" = "Unconventional T",
        "CD16+ NK cells" = "NK cells", "CD16- NK cells" = "NK cells", "Cycling NK cells" = "NK cells", "Naive B cells" = "B cells",
        "Memory B cells" = "B cells", "Plasma cells" = "B cells", "Classical monocytes" = "Monocytes", "Non-classical monocytes" = "Monocytes",
        "DC2" = "DCs", "DC1" = "DCs", "pDC" = "DCs", "Basophils" = "Granulocytes", "HSC/MPP" = "Progenitor", "Megakaryocytes/platelets" = "Platelets",
        "Platelet complexes" = "Platelets")   # platelets bound to other cells (no DE unit), a shade of the platelet lineage
blood_labels <- unique(CELLS$label[CELLS$tissue == "blood"]); stopifnot(all(blood_labels %in% names(BL)))
BLD <- data.frame(label = names(BL), lineage = unname(BL))[names(BL) %in% blood_labels, ]
# shades of the lineage colour, dark to light, in the lineage's order
shade <- function(D, base) { D$colour <- NA
  for (l in unique(D$lineage)) { k <- which(D$lineage == l); n <- length(k)
    D$colour[k] <- if (n == 1) base[[l]] else grDevices::colorRampPalette(c(colorspace_dark(base[[l]]), base[[l]], colorspace_light(base[[l]])))(n) }
  D }
colorspace_dark <- function(x) grDevices::rgb(t(grDevices::col2rgb(x) * 0.6), maxColorValue = 255)
colorspace_light <- function(x) grDevices::rgb(t(255 - (255 - grDevices::col2rgb(x)) * 0.45), maxColorValue = 255)
LL <- shade(LL, LUNG_LIN); LL$number <- seq_len(nrow(LL))
BLD <- shade(BLD, BLOOD_LIN); BLD$number <- seq_len(nrow(BLD))
key_of <- function(t) if (t == "blood") BLD else LL

# ---- UMAP panels: the same size, rasterised points, axis lines without ticks -----------------------------------------------
umap_theme <- theme_nature() + theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
  axis.line = element_line(colour = COL_INK, linewidth = 0.3), axis.title = element_text(size = FS),
  plot.title = element_text(size = BASE_SIZE, face = "bold", hjust = 0.5, margin = margin(b = 2)), legend.position = "none",
  plot.margin = margin(2, 3, 2, 3), aspect.ratio = 1)   # every UMAP the same size (square)
# rasterised at 1,200 x 1,200 pixels, about 600 dpi at the printed size; scattermore's pointsize is in raster pixels, so it is
# scaled by the same factor to keep the points' printed size
UMAP_PX <- 1200
umap_points <- function(d, col) geom_scattermore(data = d, aes(x, y, colour = .data[[col]]), pointsize = 2.6 * UMAP_PX / 1000, alpha = 0.4,
                                                  pixels = c(UMAP_PX, UMAP_PX), interpolate = TRUE)
# cluster numbers: each number starts at the densest region of its cell type (dense_centre(): on a grid of DENS_MM squares over
# the panel, the square with the most cells of the type; the number at the median of the cells in it and its eight neighbours);
# numbers whose boxes overlap (measured in mm on the U x U panel, bold 6 pt plus the white outline) are pushed apart along the
# shorter overlap, kept inside the panel, until none overlaps; a number moved more than LEAD_MM from its centre gets a thin
# leader line to it (logged)
LEAD_MM <- 3
DENS_MM <- 2
dense_centre <- function(d, U) {
  sx <- U / (diff(range(d$x)) * 1.1); sy <- U / (diff(range(d$y)) * 1.1)
  d$bx <- floor((d$x - min(d$x)) * sx / DENS_MM); d$by <- floor((d$y - min(d$y)) * sy / DENS_MM)
  do.call(rbind, lapply(split(d, d$label, drop = TRUE), function(e) {
    tb <- aggregate(x ~ bx + by, e, length); b <- tb[which.max(tb$x), ]
    k <- abs(e$bx - b$bx) <= 1 & abs(e$by - b$by) <= 1
    data.frame(label = e$label[1], x = median(e$x[k]), y = median(e$y[k])) })) }
place_numbers <- function(cen, d, U, tag) {
  sx <- U / (diff(range(d$x)) * 1.1); sy <- U / (diff(range(d$y)) * 1.1)       # mm per unit (ggplot's 5% expansion each side)
  x0 <- min(d$x) - 0.05 * diff(range(d$x)); y0 <- min(d$y) - 0.05 * diff(range(d$y))
  X <- (cen$x - x0) * sx; Y <- (cen$y - y0) * sy; X0 <- X; Y0 <- Y; n <- nrow(cen)
  w <- mmw(as.character(cen$number), FS, "bold") + 0.7; h <- rep(FS / .pt * 0.85 + 0.6, n)
  for (it in 1:5000) { moved <- FALSE
    for (i in seq_len(n - 1)) for (j in (i + 1):n) {
      ox <- (w[i] + w[j]) / 2 - abs(X[i] - X[j]); oy <- (h[i] + h[j]) / 2 - abs(Y[i] - Y[j])
      if (ox > 0 && oy > 0) { moved <- TRUE
        if (ox <= oy) { s <- if (X[i] >= X[j]) 1 else -1; X[i] <- X[i] + s * (ox / 2 + 0.02); X[j] <- X[j] - s * (ox / 2 + 0.02) }
        else { s <- if (Y[i] >= Y[j]) 1 else -1; Y[i] <- Y[i] + s * (oy / 2 + 0.02); Y[j] <- Y[j] - s * (oy / 2 + 0.02) } } }
    X <- pmin(pmax(X, w / 2), U - w / 2); Y <- pmin(pmax(Y, h / 2), U - h / 2)
    if (!moved) break }
  stopifnot(!moved)
  cen$disp <- sqrt((X - X0)^2 + (Y - Y0)^2); cen$leader <- cen$disp > LEAD_MM
  cen$nx <- X / sx + x0; cen$ny <- Y / sy + y0
  log_msg(tag, ": numbers moved (mm) ", paste0(cen$number[cen$disp > 0.05], " ", round(cen$disp[cen$disp > 0.05], 1), collapse = ", "),
          "; leader lines: ", if (any(cen$leader)) paste(cen$number[cen$leader], collapse = ", ") else "none")
  cen }
panel_ct <- function(t, U) { d <- CELLS[CELLS$tissue == t, ]; K <- key_of(t); K <- K[K$label %in% d$label, ]
  d$label <- factor(d$label, levels = K$label)
  cen <- dense_centre(d, U); cen$number <- K$number[match(cen$label, K$label)]
  cen <- place_numbers(cen, d, U, paste("Fig 3B", TISSUE_WORD[[t]]))
  # comparison with a placement at the median of all the type's cells, for the log
  old <- aggregate(cbind(x, y) ~ label, d, median); old$number <- K$number[match(old$label, K$label)]
  old <- place_numbers(old, d, U, paste("Fig 3B", TISSUE_WORD[[t]], "(numbers at the median)"))
  o <- match(cen$label, old$label); mv <- sqrt(((cen$nx - old$nx[o]) * U / (diff(range(d$x)) * 1.1))^2 + ((cen$ny - old$ny[o]) * U / (diff(range(d$y)) * 1.1))^2)
  log_msg("Fig 3B ", TISSUE_WORD[[t]], ": numbers more than 2 mm from the median position: ",
          if (any(mv > 2)) paste0(cen$number[mv > 2], " (", round(mv[mv > 2], 1), " mm)", collapse = ", ") else "none")
  ggplot() + umap_points(d, "label") + scale_colour_manual(values = setNames(K$colour, K$label)) +
    geom_segment(data = cen[cen$leader, ], aes(x, y, xend = nx, yend = ny), linewidth = 0.2, colour = COL_INK) +
    geom_text_repel(data = cen, aes(nx, ny, label = number), size = FS / .pt, family = FONT_FAMILY, fontface = "bold", seed = 42,
                    force = 0, force_pull = 0, max.iter = 0, max.time = 0, box.padding = 0, point.padding = 0,
                    min.segment.length = Inf, max.overlaps = Inf, bg.colour = "white", bg.r = 0.12) +   # at the placed positions, white outline
    labs(x = "UMAP 1", y = "UMAP 2", title = TISSUE_WORD[[t]]) + umap_theme }
CO_SHOWN <- COHORT_ORDER[COHORT_ORDER %in% CELLS$cohort[CELLS$tissue %in% c("parenchyma", "blood")]]
CO_PAL <- COHORT_COLOURS[CO_SHOWN]; stopifnot(!anyNA(CO_PAL))   # the cohort palette of figure_style.R
panel_cohort <- function(t) { d <- CELLS[CELLS$tissue == t, ]; d$cohort <- factor(d$cohort, levels = CO_SHOWN)
  ggplot() + umap_points(d, "cohort") + scale_colour_manual(values = CO_PAL) + labs(x = "UMAP 1", y = "UMAP 2", title = TISSUE_WORD[[t]]) + umap_theme }

# ---- legends, drawn with grid in mm: a bold title (the tissues the key applies to), then entries of number (right-aligned),
# round key and label, in columns of `rows` entries, PITCH mm a line
KEY_D <- 1.5 * .pt / 2 * 0.352778 * 2                    # key diameter (mm), as geom_point size 1.5
NUM_W <- max(mmw(as.character(1:48), FS)); ENTRY_GAP <- 2.5
entry_w <- function(lab) NUM_W + 0.8 + KEY_D + 1 + max(mmw(lab, FS))
key_cols <- function(K, ncol) { per <- ceiling(nrow(K) / ncol); split(seq_len(nrow(K)), (seq_len(nrow(K)) - 1) %/% per) }
key_size <- function(K, ncol, pitch) { cols <- key_cols(K, ncol)
  c(w = sum(vapply(cols, function(k) entry_w(display(K$label[k])), 0)) + ENTRY_GAP * (ncol - 1), h = (1 + max(lengths(cols))) * pitch) }
draw_key <- function(K, ncol, pitch, title, x, ytop, numbers = TRUE) { cols <- key_cols(K, ncol)
  tx <- function(lab, x, y, just = "left", face = "plain") grid::grid.text(lab, x = unit(x, "mm"), y = unit(y, "mm"), just = c(just, "centre"),
    gp = grid::gpar(fontsize = FS, fontfamily = FONT_FAMILY, fontface = face))
  tx(title, x, ytop - pitch / 2, face = "bold"); cx <- x
  for (k in cols) { y <- ytop - pitch * (seq_along(k) + 0.5)
    if (numbers) tx(as.character(K$number[k]), cx + NUM_W, y, "right")
    xk <- cx + if (numbers) NUM_W + 0.8 + KEY_D / 2 else KEY_D / 2
    grid::grid.points(unit(rep(xk, length(k)), "mm"), unit(y, "mm"), pch = 16, size = unit(KEY_D, "mm"), gp = grid::gpar(col = K$colour[k]))
    tx(display(K$label[k]), xk + KEY_D / 2 + 1, y)
    cx <- cx + entry_w(display(K$label[k])) - (if (numbers) 0 else NUM_W + 0.8) + ENTRY_GAP } }

# ---- assembly: B a 2 x 2 grid of UMAPs with the cell-type keys in a column to its right (lung key, then blood key, from the
# top of the grid and no taller than it); C the parenchyma and blood UMAPs by cohort in the grid's two columns at the same size,
# the cohort keys in the same column. Every UMAP the same square size U, solved so that grid and legend column fill 180 mm. Each
# key takes one column of entries, or two when one does not fit the grid's height; the line pitch stretches (2.2 to 2.6 mm) to
# fill the grid's height
W <- 180; GAP_L <- 3; PITCH_MIN <- 2.2; PITCH_MAX <- 2.6
fixp <- function(p, U) patchwork::patchworkGrob(p + plot_layout(widths = unit(U, "mm"), heights = unit(U, "mm")))
gsize <- function(g) c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)), h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
pdf(NULL)
CO_T <- CO$tissue[match(CO_SHOWN, CO$cohort)]
COK <- list(parenchyma = data.frame(label = COHORT_LABEL[CO_SHOWN[CO_T == "parenchyma"]], colour = CO_PAL[CO_T == "parenchyma"], number = NA),
            blood = data.frame(label = COHORT_LABEL[CO_SHOWN[CO_T == "blood"]], colour = CO_PAL[CO_T == "blood"], number = NA))
# the legend column's width for a choice of columns per key; the UMAP size it leaves; the grid's height at that size
lay <- function(nL, nB) {
  LWc <- max(key_size(LL, nL, PITCH_MIN)[["w"]], key_size(BLD, nB, PITCH_MIN)[["w"]],
             max(mmw(c(COK$parenchyma$label, COK$blood$label), FS)) + KEY_D + 1, mmw("Parenchyma, distal airway, BAL", FS, "bold"))
  extra <- gsize(fixp(panel_cohort("blood"), 50)) - c(50, 50)        # a UMAP's title, axis titles and margins (mm)
  U <- (W - LWc - GAP_L - 2 * extra[["w"]]) / 2
  lines <- (1 + max(lengths(key_cols(LL, nL)))) + 1 + (1 + max(lengths(key_cols(BLD, nB))))   # titles, entries, a blank line between
  list(nL = nL, nB = nB, LW = LWc, U = U, extra = extra, gridH = 2 * (U + extra[["h"]]), lines = lines) }
cand <- list(lay(1, 1), lay(2, 1), lay(1, 2), lay(2, 2))
fits <- Filter(function(L) L$lines * PITCH_MIN <= L$gridH, cand)
if (!length(fits)) stop("Fig 3: the keys do not fit the grid's height even in two columns each")
L <- fits[[which.max(vapply(fits, function(L) L$U, 0))]]                 # the largest UMAPs among the arrangements that fit
PITCH <- min(PITCH_MAX, L$gridH / L$lines); U <- L$U
log_msg("Fig 3: UMAP ", round(U, 1), " mm; legend column ", round(L$LW, 1), " mm; keys: lung ", L$nL, " column(s), blood ", L$nB,
        " column(s); line pitch ", round(PITCH, 2), " mm; keys ", round(L$lines * PITCH, 1), " mm tall, grid ", round(L$gridH, 1), " mm")
# UMAP_PARENCHYMA_PDF=<file>: only panel B's parenchyma UMAP at its size in the figure, without its numbers, leader lines (every
# layer after the points) and title; nothing else is drawn
umap_only <- Sys.getenv("UMAP_PARENCHYMA_PDF")
if (nzchar(umap_only)) {
  p <- panel_ct("parenchyma", U); p$layers <- p$layers[1]
  g <- fixp(p + labs(title = NULL), U); s <- gsize(g)
  grDevices::cairo_pdf(umap_only, width = s[["w"]] / 25.4, height = s[["h"]] / 25.4, bg = "white", family = FONT_FAMILY)
  grid::grid.newpage(); grid::grid.draw(g); invisible(grDevices::dev.off())
  log_msg("  Saved: ", umap_only, " | ", round(s[["w"]], 1), " x ", round(s[["h"]], 1), " mm"); quit(save = "no") }
G <- list(parenchyma = panel_ct("parenchyma", U), distal_airway = panel_ct("distal_airway", U), bal = panel_ct("bal", U), blood = panel_ct("blood", U))
GC <- list(parenchyma = panel_cohort("parenchyma"), blood = panel_cohort("blood"))
G <- lapply(G, fixp, U = U); GC <- lapply(GC, fixp, U = U); s1 <- gsize(G[[1]])
GAP_C <- 5                                                              # between panels B and C (room for C's tag)
H <- 2 * s1[["h"]] + GAP_C + s1[["h"]]
xL <- 2 * s1[["w"]] + GAP_L
out <- Sys.getenv("FIG3BC_PDF", tempfile(fileext = ".pdf"))
grDevices::cairo_pdf(out, width = W / 25.4, height = H / 25.4, bg = "white", family = FONT_FAMILY); grid::grid.newpage()
pl <- function(g, x, ytop) { grid::pushViewport(grid::viewport(x = unit(x, "mm"), y = unit(ytop, "mm"), width = unit(s1[["w"]], "mm"),
  height = unit(s1[["h"]], "mm"), just = c("left", "top"))); grid::grid.draw(g); grid::popViewport() }
pl(G$parenchyma, 0, H); pl(G$distal_airway, s1[["w"]], H); pl(G$bal, 0, H - s1[["h"]]); pl(G$blood, s1[["w"]], H - s1[["h"]])
yC <- H - 2 * s1[["h"]] - GAP_C; pl(GC$parenchyma, 0, yC); pl(GC$blood, s1[["w"]], yC)
# keys: the lung key from the top of the grid, a blank line, the blood key; the cohort keys from the top of panel C
draw_key(LL, L$nL, PITCH, "Parenchyma, distal airway, BAL", xL, H)
draw_key(BLD, L$nB, PITCH, "Blood", xL, H - (1 + max(lengths(key_cols(LL, L$nL))) + 1) * PITCH)
draw_key(COK$parenchyma, 1, PITCH, "Parenchyma", xL, yC, numbers = FALSE)
draw_key(COK$blood, 1, PITCH, "Blood", xL, yC - (1 + nrow(COK$parenchyma) + 1) * PITCH, numbers = FALSE)
tg <- function(l, y) grid::grid.text(l, x = unit(0, "mm"), y = unit(y, "mm"), just = c("left", "top"),
  gp = grid::gpar(fontsize = BASE_SIZE, fontface = "bold", fontfamily = FONT_FAMILY))
tg("B", H); tg("C", yC)
invisible(grDevices::dev.off())
log_msg("  Saved: ", out, " | ", W, " x ", round(H, 1), " mm; right edge of the keys ", round(xL + L$LW, 1), " mm")

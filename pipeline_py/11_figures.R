#!/usr/bin/env Rscript
################################################################################
# 11_figures.R -- step 11, every figure of the article, one section (a function) per figure. The headers of the sections describe
# the figures, with their inputs and outputs.
# Usage: Rscript --vanilla pipeline_py/11_figures.R [name ...]     from the root of the repository
#   without a name every figure is drawn, with names only those, for example: 11_figures.R genes power
#   audit         Figure 1
#   atlas         Figure 2, panels B and C (panel A is figure_atlas_scheme.tex and figure_atlas.tex joins the panels)
#   composition   Figure 3
#   genes         Figure 4
#   gene_sets     Figure 5
#   power         Figure 6
#   prisma        Supplementary Figure S1
#   pathways      Supplementary Figure S2
# Output: manuscript/figures/figure_<name>.pdf; atlas writes its two panels to $ATLAS_PANELS_PDF (default a temporary file)
# Each section has its own variables. The other helpers of lib/ (figure_style.R, figure_labels.R, figure_groups.R) read some of them (FS,
# rd, TIS_DIR), so each section sources them for itself. The code of a section is not indented.
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_functions.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

# =============================================================================
# audit -- Figure 1, the reporting and availability audit of the 32 studies:
#   - columns: 14 variables in three groups (Analysis, Clinical description, Availability); each cell the study's category
#     for the variable, on the audit ramp from the best category (darkest) to the worst (lightest); not applicable (no DE
#     test) is a blank cell; values from pipeline_py/inputs/review/audit_verified.tsv;
#   - legends: one key per set of variables with the same levels;
#   - marginal totals: studies per category of each variable on top (with the number in the best category), variables per
#     study in the best or an intermediate category on the right (the worst level not drawn);
#   - rows: ordered by hierarchical clustering of the categories (share of variables in different categories, average
#     linkage), labelled by first author and year; a mark beside each row for the studies whose data were reanalysed.
# Output: manuscript/figures/figure_audit.pdf
# =============================================================================
fig_audit <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures"); dir.create(OUTF, showWarnings = FALSE, recursive = TRUE)
REVIEW <- file.path(PROJECT_ROOT, "pipeline_py", "inputs", "review")
rd <- function(f) read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character(0))
who <- function(lbl) sub("^(\\S+) ((19|20)\\d\\d).*$", "\\1 \\2", lbl)
audit_long <- function() {   # the 32 studies of the review (screening.tsv tier), labels as first author and year
  scr <- rd(file.path(REVIEW, "screening.tsv")); scr <- scr[scr$tier != "", ]
  T <- data.frame(record_id = scr$record_id, study = who(scr$study_label), tier = scr$tier, stringsAsFactors = FALSE)
  dup <- T$study %in% T$study[duplicated(T$study)]                       # two reports of one year -> a, b
  T$study[dup] <- ave(T$study[dup], T$study[dup], FUN = function(v) paste0(v, letters[seq_along(v)]))
  T
}

T <- audit_long(); stopifnot(nrow(T) == 32)
# the 14 audited variables and their verified levels (pipeline_py/inputs/review/audit_verified.tsv)
V <- read.delim(file.path(REVIEW, "audit_verified.tsv"), sep = "\t", quote = "", stringsAsFactors = FALSE, na.strings = character(0))
stopifnot(setequal(V$record_id, T$record_id), nrow(V) == 14 * nrow(T))
val <- function(var) { x <- V[V$variable == var, ]; stopifnot(nrow(x) == nrow(T)); x$level[match(T$record_id, x$record_id)] }
cap <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
NA_CAT <- "No DE test"
LEVELS <- c("best", "intermediate", "worst")
lv <- function(best, intermediate = character(0), worst) list(best = best, intermediate = intermediate, worst = worst)
item <- function(var, group, m) list(var, group, m, cap(val(var)))
REP2 <- lv("Reported", worst = "Not found"); AV2 <- lv("Available", worst = "Not available")
ITEMS <- list(
  item("DE unit", "Analysis", lv("Donor as the unit", "Both", c("Cells as replicates", "Not determined"))),
  item("DE covariates", "Analysis", lv("Yes", worst = "No")),
  item("Multiple testing", "Analysis", lv("Adjusted", worst = c("Nominal p only", "Not found"))),
  item("Age", "Clinical description", REP2), item("Sex", "Clinical description", REP2),
  item("Smoking", "Clinical description", REP2), item("GOLD grade", "Clinical description", REP2),
  item("Raw reads", "Availability", lv("Open", "Controlled access or deposited, not released", "Not deposited or on request")),
  item("Processed data", "Availability", lv("Public", "Partial", "Not public")),
  item("Age per donor", "Availability", AV2), item("Sex per donor", "Availability", AV2),
  item("Smoking per donor", "Availability", AV2), item("GOLD per donor", "Availability", AV2),
  item("Code", "Availability", lv("Public, with the DE step", "Public, without the DE step", "Not public")))
GROUPS <- c("Analysis", "Clinical description", "Availability")
items <- vapply(ITEMS, `[[`, "", 1)
LVF <- c(best = COL_AUDIT_MAIN, intermediate = COL_AUDIT_ELSEWHERE, worst = COL_AUDIT_NOT_FOUND)
L <- do.call(rbind, lapply(ITEMS, function(it) { v <- unname(it[[4]]); m <- it[[3]]
  lev <- vapply(v, function(x) if (x == NA_CAT) NA_character_ else names(m)[vapply(m, function(cs) x %in% cs, TRUE)][1], "")
  stopifnot(!anyNA(v), !anyNA(lev[v != NA_CAT]))
  data.frame(record_id = T$record_id, study = T$study, field = it[[1]], group = it[[2]], cat = v, level = unname(lev),
             rank = match(unname(lev), LEVELS), fill = unname(LVF[lev])) }))
# labels in the analysis columns: B (both units), C (cells as replicates) and ND (not determined, or multiple testing not found)
UL <- c("Both" = "B", "Cells as replicates" = "C", "Not determined" = "ND")

# rows: hierarchical clustering of the displayed levels (share of items at a different level, average linkage)
W <- reshape(transform(L, lab = ifelse(is.na(level), "na", level))[, c("study", "field", "lab")], idvar = "study", timevar = "field", direction = "wide"); M <- as.matrix(W[, -1]); rownames(M) <- W$study
D <- as.dist(outer(seq_len(nrow(M)), seq_len(nrow(M)), Vectorize(function(i, j) mean(M[i, ] != M[j, ]))))
ord <- rownames(M)[hclust(D, method = "average")$order]
L$study <- factor(L$study, levels = rev(ord)); L$field <- factor(L$field, levels = items); L$group <- factor(L$group, levels = GROUPS)
L$mark <- ifelse(L$field == "DE unit" & L$cat %in% names(UL), UL[L$cat],
                 ifelse(L$field == "Multiple testing" & L$cat == "Not found", "ND", ""))

# use of the study's data (cohorts.tsv: the study that produced each cohort)
CO <- read.delim(file.path(REVIEW, "cohorts.tsv"), comment.char = "#", colClasses = "character")
scr <- rd(file.path(REVIEW, "screening.tsv"))
REC <- c(Bui2021 = "PMID:33106805", Kaur2026 = "OTHER:kaur2026")   # screening record of the study
crec <- ifelse(CO$cohort %in% names(REC), REC[CO$cohort], scr$record_id[match(CO$pmid, scr$pmid)]); stopifnot(length(unique(crec)) == nrow(CO))
T$use <- ifelse(T$record_id %in% crec, "own", ifelse(grepl("reanalysis", T$tier), "reuse", "none"))
stopifnot(sum(T$use == "own") == nrow(CO), sum(T$use == "reuse") == 0)

th_strip <- theme(strip.text = element_text(size = BASE_SIZE - 1, face = "bold"), panel.spacing.x = unit(1, "mm"))
frame <- theme(panel.border = element_rect(fill = NA, colour = COL_INK, linewidth = FRAME_LW))   # one frame per panel row
pA <- ggplot(L, aes(field, study)) + geom_blank() +
  geom_tile(data = L[!is.na(L$fill), ], aes(fill = fill), colour = TILE_GAP, linewidth = TILE_GAP_LW) +
  geom_text(data = L[nzchar(L$mark), ], aes(label = mark, colour = ifelse(level == "best", COL_PAPER, COL_INK)), size = (BASE_SIZE - 1) / .pt,
            family = FONT_FAMILY) + scale_colour_identity() +   # white on the dark level
  scale_fill_identity() + facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_x_discrete(expand = expansion(add = 0.5)) + scale_y_discrete(expand = expansion(add = 0.5)) +
  labs(x = NULL, y = NULL) + theme_nature() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + th_strip + theme(strip.text = element_blank()) + frame
# marginal bars: rounded top corners, a flat base, on white, the count above in black, stacked in the audit blues of the levels
# they count, best at the base, then intermediate; the worst level is not drawn and is read from the matrix, as the
# studies with no DE test, which no level counts. Corner radii in mm converted to each axis's data units
BODYH <- round(170 * (4 + length(ord)) / (4 + 42))     # mm: body height
COLMM <- 7.8; TOPMM <- BODYH * 4 / (4 + length(ord)) - 3; ROWMM <- BODYH / (4 + length(ord))   # approx. column, top-panel and row mm
B_W <- 0.7; B_R <- 0.6                                 # bar width (columns or rows) and corner radius (mm)
stack_poly <- function(pos, seg, horiz, rx, ry) do.call(rbind, lapply(seq_len(nrow(seg)), function(i) {
  m <- if (seg$top[i]) rbar(pos[i] - B_W / 2, pos[i] + B_W / 2, seg$v0[i], seg$v1[i], rx, ry, k = 8)
       else cbind(c(pos[i] - B_W / 2, pos[i] - B_W / 2, pos[i] + B_W / 2, pos[i] + B_W / 2), c(seg$v0[i], seg$v1[i], seg$v1[i], seg$v0[i]))
  d <- if (horiz) data.frame(x = m[, 2], y = m[, 1]) else data.frame(x = m[, 1], y = m[, 2])
  cbind(d, id = paste(seg$key[i], seg$rank[i]), fill = seg$fill[i]) }))
stack_segs <- function(D, key) {                       # D: key, rank (1 best, 2 intermediate), n, fill
  D <- D[D$rank <= 2 & D$n > 0, ]; D <- D[order(D[[key]], D$rank), ]
  do.call(rbind, lapply(split(D, D[[key]], drop = TRUE), function(z) {
    z$v1 <- cumsum(z$n); z$v0 <- z$v1 - z$n; z$top <- seq_len(nrow(z)) == nrow(z); z$key <- z[[key]]; z })) }
# top: studies per level of each item, the number at the best level above
TOP <- aggregate(record_id ~ field + group + rank + fill, data = L[!is.na(L$fill), ], FUN = length); names(TOP)[names(TOP) == "record_id"] <- "n"
TOP$field <- factor(TOP$field, levels = items); TOP$group <- factor(TOP$group, levels = GROUPS)
TOP$xi <- ave(as.integer(TOP$field), TOP$group, FUN = function(v) match(v, sort(unique(v))))
ST <- stack_segs(TOP, "field"); ST$group <- TOP$group[match(ST$field, TOP$field)]; ST$xi <- TOP$xi[match(ST$field, TOP$field)]
YPM <- (nrow(T) * 1.25) / TOPMM                          # top panel: data units per mm
PT <- do.call(rbind, lapply(split(ST, ST$field, drop = TRUE), function(z) cbind(stack_poly(z$xi, z, FALSE, B_R / COLMM, B_R * YPM), group = z$group[1])))
TT <- do.call(rbind, lapply(split(ST, ST$field, drop = TRUE), function(z) data.frame(field = z$field[1], group = z$group[1], xi = z$xi[1],
  y = max(z$v1), best = sum(z$n[z$rank == 1]))))
CX <- unique(TOP[, c("group", "xi")])
pT <- ggplot() + geom_blank(data = rbind(transform(CX, x = xi - 0.5), transform(CX, x = xi + 0.5)), aes(x, 0)) +
  geom_polygon(data = PT, aes(x, y, group = id, fill = fill), colour = NA) +
  geom_text(data = TT, aes(xi, y, label = best), vjust = -0.4, size = (BASE_SIZE - 1) / .pt, family = FONT_FAMILY, colour = COL_INK) +
  scale_fill_identity() + facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(limits = c(0, nrow(T) * 1.25), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_nature() + th_strip +
  theme(axis.text = element_blank(), panel.grid = element_blank(), plot.margin = margin(2, 2, 0, 2)) + coord_cartesian(clip = "off")
# right: items per study at the best and intermediate level, the number at the best level at the end of the bar
RT <- aggregate(field ~ study + level, data = L[!is.na(L$level), ], FUN = length); names(RT)[names(RT) == "field"] <- "n"
RT$rank <- match(RT$level, names(LVF)); RT$fill <- unname(LVF[RT$level]); RT$yi <- match(as.character(RT$study), levels(L$study))
SR <- stack_segs(RT, "study"); SR$yi <- RT$yi[match(SR$study, RT$study)]
XMAX <- length(items) + 2; XPM <- XMAX / (5 * COLMM)    # right panel: data units per mm
PR <- do.call(rbind, lapply(split(SR, SR$study, drop = TRUE), function(z) stack_poly(z$yi, z, TRUE, B_R / ROWMM, B_R * XPM)))
RL <- do.call(rbind, lapply(split(SR, SR$study, drop = TRUE), function(z) data.frame(yi = z$yi[1], x = max(z$v1), best = sum(z$n[z$rank == 1]))))
pR <- ggplot() + geom_polygon(data = PR, aes(x, y, group = id, fill = fill), colour = NA) +
  geom_text(data = RL, aes(x, yi, label = best), hjust = -0.3, size = (BASE_SIZE - 1) / .pt, family = FONT_FAMILY, colour = COL_INK) +
  scale_fill_identity() + scale_y_continuous(limits = c(0.5, length(levels(L$study)) + 0.5), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, XMAX), expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  annotation_custom(grid::textGrob("Items per study", y = unit(-5.2, "mm"), gp = grid::gpar(fontsize = BASE_SIZE - 1, fontfamily = FONT_FAMILY)),
                    xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = -Inf) + coord_cartesian(clip = "off") + theme_nature() +
  theme(axis.text = element_blank(), panel.grid = element_blank(), plot.margin = margin(2, 2, 2, 0))
# data use: filled circle, the study produced an analysed cohort
U <- data.frame(study = factor(T$study, levels = rev(ord)), use = T$use)
pU <- ggplot(U[U$use != "none", ], aes(1, study)) + geom_point(aes(shape = use), size = 1.2, stroke = 0.4, colour = COL_INK) +
  scale_shape_manual(values = c(own = 16, reuse = 1), guide = "none") +
  scale_y_discrete(limits = rev(ord), expand = expansion(add = 0.5)) + scale_x_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_nature() + theme(axis.text = element_blank(), plot.margin = margin(2, 0, 2, 0))

# legends at the bottom left, one block per item group: the group's items (items with the same mapping share a line), each
# with a key per level it uses and what that level means; a last block for the labels, blank cells, data-use marks and
# dagger. Text measured with the font and wrapped to the block (4 blocks across 180 mm; x in mm)
grDevices::cairo_pdf(tempfile(fileext = ".pdf")); invisible(grid::grid.newpage())
tw6 <- function(x, face = "plain") grid::convertWidth(grid::grobWidth(grid::textGrob(x, gp = grid::gpar(fontsize = BASE_SIZE - 1,
  fontfamily = FONT_FAMILY, fontface = face))), "mm", valueOnly = TRUE)
wrapmm <- function(x, w, face = "plain") { tk <- strsplit(x, " ", fixed = TRUE)[[1]]; out <- tk[1]
  for (t in tk[-1]) { k <- length(out); if (tw6(paste(out[k], t), face) <= w) out[k] <- paste(out[k], t) else out <- c(out, t) }; out }
BW <- 180 / 4 - 2; KM <- grid::convertUnit(HEAT_KEY, "mm", valueOnly = TRUE); TXX <- KM + 1.2   # block width, key size, text start (mm)
low1 <- function(x) paste0(tolower(substring(x, 1, 1)), substring(x, 2))
MEAN <- list("DE unit" = c(best = "donor", intermediate = "both (B)", worst = "cells (C) or not determined (ND)"),
             "Multiple testing" = c(best = "adjusted", worst = "nominal p or not found"),
             "Raw reads" = c(best = "open", intermediate = "controlled or withheld", worst = "not deposited or on request"),
             "Code" = c(best = "with the DE step", intermediate = "without the DE step", worst = "not public"))
legend_group <- function(g) {
  its <- Filter(function(it) it[[2]] == g, ITEMS); key <- vapply(its, function(it) paste(vapply(it[[3]], paste, "", collapse = "|"), collapse = "/"), "")
  rows <- list(); y <- 0
  for (k in unique(key)) { mem <- vapply(its[key == k], `[[`, "", 1); m <- its[key == k][[1]][[3]]
    if (all(endsWith(mem, " per donor"))) mem <- c(sub(" per donor$", "", mem[-length(mem)]), mem[length(mem)])
    mem <- c(mem[1], vapply(mem[-1], function(x) if (startsWith(x, "GOLD")) x else low1(x), ""))
    nm <- if (length(mem) > 2) paste(paste(mem[-length(mem)], collapse = ", "), "and", mem[length(mem)]) else paste(mem, collapse = " and ")
    for (ln in wrapmm(nm, BW, "bold")) { rows[[length(rows) + 1]] <- data.frame(x = 0, y = y, lab = ln, fill = NA, face = "bold"); y <- y - 1 }
    use <- LEVELS[lengths(m[LEVELS]) > 0]
    lab <- if (!is.null(MEAN[[mem[1]]])) MEAN[[mem[1]]][use] else vapply(use, function(l) paste(low1(m[[l]]), collapse = " or "), "")
    for (i in seq_along(use)) { wl <- wrapmm(lab[i], BW - TXX)
      rows[[length(rows) + 1]] <- data.frame(x = TXX, y = y - seq_along(wl) + 1, lab = wl, fill = c(unname(LVF[use[i]]), rep(NA, length(wl) - 1)), face = "plain")
      y <- y - length(wl) }
    y <- y - 0.35 }
  do.call(rbind, rows) }
LG <- lapply(GROUPS, legend_group)
mk <- list(c("B", "both units"), c("C", "cells as replicates"), c("ND", "not determined"), c("", "no DE test"),
           c("\u25CF", "produced an analysed cohort"))
KX <- max(vapply(mk, function(z) tw6(z[1]), 1)) + 1.2; R <- list(); y <- 0
for (z in mk) { wl <- wrapmm(z[2], BW - KX); R[[length(R) + 1]] <- data.frame(x = KX, y = y - seq_along(wl) + 1, lab = wl, fill = NA, face = "plain")
  R[[length(R) + 1]] <- data.frame(x = 0, y = y, lab = z[1], fill = if (z[1] == "") COL_PAPER else NA, face = "plain"); y <- y - length(wl) }
y <- y - 0.35
NB <- table(tapply(is.na(L$level), L$study, sum)); stopifnot(setequal(names(NB), c("0", "3")))   # no DE test: 3 blank items
LG[[4]] <- do.call(rbind, R); invisible(grDevices::dev.off())
TITLES <- c(GROUPS, "Labels and marks")
NL <- max(vapply(LG, function(R) -min(R$y) + 1, 1)); LH6 <- 2.75                       # lines in the longest block; mm per line
blk <- function(R, ttl) ggplot(R) +
  geom_tile(data = R[!is.na(R$fill), ], aes(x = KM / 2, y = y, fill = fill), width = KM, height = 0.8,
            colour = ifelse(R$fill[!is.na(R$fill)] == COL_PAPER, COL_RULE, NA), linewidth = 0.2) +
  geom_text(aes(x = x, y = y, label = lab, fontface = face), hjust = 0, size = (BASE_SIZE - 1) / .pt, family = FONT_FAMILY) +
  scale_fill_identity() + scale_x_continuous(limits = c(0, BW + 2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-NL + 0.4, 0.6), expand = c(0, 0)) + coord_cartesian(clip = "off") +
  labs(title = ttl) + theme_void(base_family = FONT_FAMILY) +
  theme(plot.title = element_text(size = BASE_SIZE - 1, face = "bold", margin = margin(b = 1)), plot.margin = margin(2, 0, 2, 0))
pL <- wrap_plots(Map(blk, LG, TITLES), nrow = 1)
LEGH <- NL * LH6 + 6   # mm: the block titles and one line per 2.75 mm

nr <- length(ord); nc <- length(items)
body <- (pT + plot_spacer() + plot_spacer() + pA + pU + pR) + plot_layout(ncol = 3, widths = c(nc, 0.8, 5), heights = c(4, nr))
p <- body / free(pL) + plot_layout(heights = c(BODYH, LEGH))
w <- 180; h <- BODYH + LEGH + 4
save_nature_fig(p, file.path(OUTF, "figure_audit.pdf"), width = w / 25.4, height = h / 25.4)
}

# =============================================================================
# atlas -- Figure 2B and C, the integrated data (steps 02 and 03); panel A is figure_atlas_scheme.tex and figure_atlas.tex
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
#   03_annotation/cells_manual_annotation.tsv.gz}, pipeline_py/reference/hlca_hierarchy.tsv,
#   pipeline_py/inputs/review/cohorts.tsv, pipeline_py/inputs/review/screening.tsv, pipeline_py/inputs/analysis_set.tsv
# Output: panels B and C, written to $ATLAS_PANELS_PDF (default a temporary file). With UMAP_PARENCHYMA_PDF set, only the parenchyma
#   UMAP without numbers, to that file
# =============================================================================
fig_atlas <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"), local = TRUE)
suppressPackageStartupMessages({ library(hdf5r); library(scattermore); library(ggrepel) })
REVIEW <- file.path(PROJECT_ROOT, "pipeline_py", "inputs", "review")
TIS <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character(0), comment.char = cm)
LUNG <- c("parenchyma", "distal_airway", "bal")
FS <- BASE_SIZE - 1

# ---- cohorts: "first author year", the study that produced the cohort -----------------------------------------------------
CO <- rd(file.path(REVIEW, "cohorts.tsv"), "#")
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
  log_msg("  Saved: ", umap_only, " | ", round(s[["w"]], 1), " x ", round(s[["h"]], 1), " mm"); return(invisible()) }
G <- list(parenchyma = panel_ct("parenchyma", U), distal_airway = panel_ct("distal_airway", U), bal = panel_ct("bal", U), blood = panel_ct("blood", U))
GC <- list(parenchyma = panel_cohort("parenchyma"), blood = panel_cohort("blood"))
G <- lapply(G, fixp, U = U); GC <- lapply(GC, fixp, U = U); s1 <- gsize(G[[1]])
GAP_C <- 5                                                              # between panels B and C (room for C's tag)
H <- 2 * s1[["h"]] + GAP_C + s1[["h"]]
xL <- 2 * s1[["w"]] + GAP_L
out <- Sys.getenv("ATLAS_PANELS_PDF", tempfile(fileext = ".pdf"))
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
}

# =============================================================================
# composition -- Figure 3, cell-type composition (step 10).
#   A  COPD vs control: the main comparisons with a composition fit, grouped by tissue and comparison group, a "Combined" column
#      (the group's combined fit) at the end of each group that has one, set off by a thin black line;
#      rows the cell types with an effect drawn; a dot per credible effect (FDR 0.2) coloured by direction and sized by |log2FC|;
#      an effect is drawn when credible in the fit and with every alternative reference of step 10 (filled), a fit step 10 does
#      not refit draws its effects as rings (provisional); a fit not usable draws nothing
#   B  control vs control (Villasenor2023_ctrl, Zhang2025_ua_dnaz): as A, on A's rows and dot size scale
# Layout: column labels of cmp_label() (figure_labels.R), tissue and group headings on bracket lines above the panels, the column width and
# the arrangement of A and B shared with genes and gene_sets (pipeline_py/lib/figure_groups.R); A and B share their rows
# (cell types with an effect drawn in either).
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/{10_composition/composition.tsv,
#   10_composition_references/reference_sensitivity.tsv}, pipeline_py/inputs/comparisons.tsv, pipeline_py/inputs/review/cohorts.tsv,
#   pipeline_py/inputs/review/screening.tsv, pipeline_py/reference/hlca_hierarchy.tsv
# Output: manuscript/figures/figure_composition.pdf (180 mm wide); the numbers plotted in $COMPOSITION_TABLES (default tempdir())
# =============================================================================
fig_composition <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
TD <- Sys.getenv("COMPOSITION_TABLES", tempdir()); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)   # text is measured below; no Rplots.pdf in the working directory
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_groups.R"), local = TRUE)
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
draw_two(file.path(OUTF, "figure_composition.pdf"), T5, list(legend_of(pA, legend.box = "horizontal", legend.box.just = "top")))

# ---- the numbers plotted
write.table(rbind(DA, DB)[, c("tissue", "fit", "cell_type", "lfc", "state")], file.path(TD, "composition_effects.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("tables written to ", TD)
}

# =============================================================================
# genes -- Figure 4, significant genes by cell type.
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
# Layout: column labels of cmp_label() (figure_labels.R), tissue and group headings on bracket lines above the bars, the column width and
# the arrangement of A and B shared with composition and gene_sets (pipeline_py/lib/figure_groups.R); A and B share their
# rows (cell types with a significant gene in either); bars 15 mm from 1 to 10,000.
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/{05_differential_expression/<comparison>/cell_types.tsv,
#   06_meta_analysis/{groups.tsv,<group>/meta.tsv.gz,<group>/cell_types.tsv}}, results/replication/coincidence_pairs.tsv,
#   pipeline_py/inputs/comparisons.tsv, pipeline_py/inputs/review/cohorts.tsv,
#   pipeline_py/inputs/review/screening.tsv, pipeline_py/reference/hlca_hierarchy.tsv
# Output: manuscript/figures/figure_genes.pdf (180 mm wide); the numbers plotted in $GENES_TABLES (default tempdir())
# =============================================================================
fig_genes <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
RP <- file.path(PROJECT_ROOT, "results", "replication")
TD <- Sys.getenv("GENES_TABLES", tempdir()); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)   # text is measured below; no Rplots.pdf in the working directory
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_groups.R"), local = TRUE)

# ---- main comparisons
CMP <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#"); CMP <- CMP[CMP$role == "main", ]
stopifnot(all(CMP$group %in% GROUP_ORDER))

# ==== columns (slots of figure_groups.R): A the main comparisons grouped by tissue and comparison group, Table 1 order inside a group
# (year, then first author), with a "Meta-analysis" column for a group with a group meta-analysis; B the two control vs control
# comparisons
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
# figure_labels.R; blood labels that match a lung DE cell type share its row, the others form a blood block after a small gap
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
# headings above them (bracket_layers() of figure_groups.R)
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
draw_two(file.path(OUTF, "figure_genes.pdf"), T4, list(legend_of(pA, legend.box = "horizontal", legend.box.just = "top")))

# ---- the numbers plotted
wt <- function(x, f) write.table(x, file.path(TD, f), sep = "\t", quote = FALSE, row.names = FALSE)
wt(rbind(HA[, c("id", "hits", "coincide")], HB[, c("id", "hits", "coincide")]), "genes_bars.tsv")
wt(shown[order(match(shown$id, c(SA$id, SB$id)), -shown$n), c("id", "cell_type", "n")], "fig4ab_cell_types.tsv")
log_msg("tables written to ", TD)
}

# =============================================================================
# gene_sets -- Figure 5, the Hallmark gene sets (step 07), one call per comparison and set.
#   A  COPD vs control: columns the main comparisons grouped by tissue and comparison group, a "Meta-analysis"
#      column at the end of each group with a group meta-analysis (step 07 on the z statistic of the group's meta-analysis, step
#      06), set off by a thin black line; rows the Hallmark sets, ordered by agreement across the main comparisons (|up - down|
#      descending, then the comparisons split between directions ascending, then name); one
#      tile per set and column with its direction call: up when significant up (BH < 0.05) in at least one DE cell type and down
#      in none, down the reverse, both, none. Sets with no call in any column of A or B are left out
#   B  control vs control: the two control vs control comparisons (Villasenor2023_ctrl, Zhang2025_ua_dnaz),
#      a block of columns to the right of A, sharing A's rows
# Layout: sets as rows, comparisons as columns (labels at 45 degrees, cmp_label() of figure_labels.R); tissue and group headings on
# bracket lines above the columns; the column width and the arrangement of A and B shared with genes and
# composition (pipeline_py/lib/figure_groups.R).
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/07_gene_sets/gsea.tsv.gz, pipeline_py/inputs/comparisons.tsv,
#   pipeline_py/inputs/review/cohorts.tsv, pipeline_py/inputs/review/screening.tsv, pipeline_py/reference/hlca_hierarchy.tsv
# Output: manuscript/figures/figure_gene_sets.pdf (180 mm wide); the numbers plotted in $GENE_SETS_TABLES (default tempdir())
# =============================================================================
fig_gene_sets <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
TD <- Sys.getenv("GENE_SETS_TABLES", tempdir()); dir.create(TD, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_groups.R"), local = TRUE)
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
draw_two(file.path(OUTF, "figure_gene_sets.pdf"), T6, list(legend_of(pA, legend.box = "horizontal", legend.box.just = "top")))

# ---- the numbers plotted
write.table(K[, c("comparison", "set", "tested", "up", "down", "call")], file.path(TD, "gene_sets_calls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(SO, file.path(TD, "gene_sets_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log_msg("tables written to ", TD)
}

# =============================================================================
# power -- Figure 6: power of the donor-level limma-voom DE of step 05, per main comparison and DE cell type; nothing is
# refitted.
#   Per gene: the minimum detectable |log2FC| at 80% power, MDE = ncp x SE, where SE = lfcSE of step 05 (stdev.unscaled x
#   sqrt(s2.post)) and ncp solves P(|T'| > t(1 - a/2, df.total)) = 0.8 for a noncentral t T'(df.total, ncp); per-gene a from
#   BH at FDR q = 5% when a fraction pi1 = 0.05 of genes is truly DE, all detected with power 0.8: a = q pi1 0.8 /
#   (1 - q (1 - pi1)) = 0.0021. sigma_eff = SE / sqrt(1/n1 + 1/n0). Per fit the median over genes; limma's prior df
#   d0 = df.total - (n1 + n0 - p), p the columns of the fit's design (eBayes without trend or robust: one df.total per fit).
#   Per tissue (parenchyma, blood) and cell type fitted in >= 2 main comparisons of the tissue: sigma = sqrt(median over its
#   fits of each fit's median sigma_eff^2), d0 = median of its fits' d0; balanced groups, df = 2n - 2 + d0, ncp =
#   delta / (sigma sqrt(2/n)): donors per group for 1.5-, 2- and 3-fold changes, the fold change detectable with 4 per group,
#   and the curve over n (2 to 200 per group); the median and quartiles across cell types draw the line and band.
#   Per main comparison (the points of panel A): the median and interquartile range over its DE cell
#   types of the detectable fold change, at its equivalent donors per group n_eq = 2 / (1/n1 + 1/n0) (the balanced group size
#   with the same standard error; median over its cell types' fits), and the curve's prediction there (ratio on the log2 scale).
# Panels
#   A  detectable fold change against equivalent donors per group: a point per main comparison (median over its DE cell types of
#      2^median MDE) with a bar for the interquartile range across its cell types, colour the tissue, shape the comparison
#      group (GROUP_SHAPES); line and band the parenchyma and blood curves; distal airway and BAL points without a curve
#   B  donors per group to detect a 2-fold change for the median gene, per cell type fitted in >= 2 comparisons, parenchyma
#      and blood
# Inputs: pipeline_py/inputs/comparisons.tsv (role main); data/pipeline_py/py/tissues/<tissue>/02_integration/
#   05_differential_expression/<comparison>/{de_all_cell_types.tsv,cell_types.tsv}
# Outputs: results/power/{fits,donors_needed,power_curve,power_curve_summary,power_curve_check}.tsv;
#   manuscript/figures/figure_power.pdf (180 mm wide)
# =============================================================================
fig_power <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
PW <- file.path(PROJECT_ROOT, "results", "power"); dir.create(PW, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_groups.R"), local = TRUE)       # GROUP_WORD of BAL and blood
wt <- function(x, f) write.table(x, file.path(PW, f), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

Q <- 0.05; POW <- 0.8; PI1 <- 0.05; ALPHA <- Q * PI1 * POW / (1 - Q * (1 - PI1))
ncp_for <- function(df, a, pow = POW) {           # noncentral-t ncp giving power `pow` at two-sided level a
  tc <- qt(1 - a / 2, df)
  f <- function(ncp) (pt(tc, df, ncp, lower.tail = FALSE) + pt(-tc, df, ncp)) - pow
  uniroot(f, c(0, 100))$root
}

# ---- 1. per main comparison and DE cell type, from the step 05 tables
CM <- rd(file.path(PROJECT_ROOT, "pipeline_py", "inputs", "comparisons.tsv"), "#"); CM <- CM[CM$role == "main", ]
G <- list()
FT <- do.call(rbind, lapply(seq_len(nrow(CM)), function(i) {
  d <- file.path(TIS_DIR, CM$tissue[i], "02_integration", "05_differential_expression", CM$comparison[i])
  ct <- rd(file.path(d, "cell_types.tsv")); ct <- ct$cell_type[tolower(ct$tested) == "true"]
  x <- as.data.frame(data.table::fread(file.path(d, "de_all_cell_types.tsv"), sep = "\t", na.strings = c("", "NA")))
  stopifnot(setequal(unique(x$cell_type), ct))
  do.call(rbind, lapply(ct, function(k) {
    y <- x[x$cell_type == k, ]; dft <- unique(y$df_total); n1 <- unique(y$n_case); n0 <- unique(y$n_control)
    stopifnot(length(dft) == 1, length(n1) == 1, length(n0) == 1, length(unique(y$design)) == 1, !anyNA(y$lfcSE))
    p <- if (y$design[1] == "~ sex + condition") 3 else if (y$design[1] == "~ condition") 2 else stop(y$design[1])
    ncp <- ncp_for(dft, ALPHA); mde <- ncp * y$lfcSE
    G[[paste(CM$comparison[i], k)]] <<- data.frame(variable = y$variable, lfcSE = y$lfcSE, mde = mde)
    data.frame(comparison = CM$comparison[i], tissue = CM$tissue[i], group = CM$group[i], cell_type = k, n_case = n1,
               n_control = n0, design = y$design[1], df_total = dft, d0 = dft - (n1 + n0 - p), genes = nrow(y), ncp = ncp,
               mde_median = median(mde), fc_median = 2^median(mde), sigma_eff_median = median(y$lfcSE / sqrt(1 / n1 + 1 / n0)),
               sigma2_eff_median = median((y$lfcSE / sqrt(1 / n1 + 1 / n0))^2))
  }))
}))
stopifnot(FT$d0 > 0)
wt(transform(FT, d0 = round(d0, 3), ncp = round(ncp, 5), mde_median = signif(mde_median, 6), fc_median = signif(fc_median, 6),
             sigma_eff_median = signif(sigma_eff_median, 6), sigma2_eff_median = signif(sigma2_eff_median, 6)), "fits.tsv")

# ---- 2. donors needed (balanced groups), per tissue and cell type
tpow <- function(df, ncp, tc) {               # two-sided power of a noncentral t
  v <- suppressWarnings(pt(tc, df, ncp, lower.tail = FALSE) + pt(-tc, df, ncp))
  if (is.nan(v) && ncp > tc) 1 else v
}
power <- function(n, delta, sigma, d0, alpha) {
  df <- 2 * n - 2 + d0; tpow(df, delta / (sigma * sqrt(2 / n)), qt(1 - alpha / 2, df))
}
n_needed <- function(delta, sigma, d0, alpha, nmax = 2000) {
  for (n in 2:nmax) if (power(n, delta, sigma, d0, alpha) >= POW) return(n)
  NA_integer_
}
lfc_detectable <- function(n, sigma, d0, alpha)                  # |log2FC| detected with 80% power at n per group
  uniroot(function(d) power(n, d, sigma, d0, alpha) - POW, c(1e-3, 20), tol = 1e-8)$root
FCS <- c(1.5, 2, 3); N_REF <- 4
V <- do.call(rbind, lapply(c("parenchyma", "blood"), function(tis) {
  x <- FT[FT$tissue == tis, ]
  do.call(rbind, lapply(sort(unique(x$cell_type), method = "radix"), function(ct) {
    y <- x[x$cell_type == ct, ]
    data.frame(tissue = tis, cell_type = ct, comparisons = nrow(y), sigma = sqrt(median(y$sigma2_eff_median)), d0 = median(y$d0))
  }))
}))
N <- V; N$sigma_median <- round(V$sigma, 3); N$d0_median <- round(V$d0, 1); N$sigma <- N$d0 <- NULL
for (fc in FCS) N[[sprintf("n_per_group_fc%g", fc)]] <- mapply(function(s, d) n_needed(log2(fc), s, d, ALPHA), V$sigma, V$d0)
N[[sprintf("fc_detectable_n%d", N_REF)]] <- round(2^mapply(function(s, d) lfc_detectable(N_REF, s, d, ALPHA), V$sigma, V$d0), 3)
N <- N[order(N$tissue, -N$comparisons, N$n_per_group_fc1.5), ]
wt(N, "donors_needed.tsv")
mde_at <- function(n1, n0, sigma, d0, alpha) {                  # |log2FC| with 80% power at n1 v n0
  se <- sigma * sqrt(1 / n1 + 1 / n0); df <- n1 + n0 - 2 + d0; tc <- qt(1 - alpha / 2, df)
  uniroot(function(d) tpow(df, d / se, tc) - POW, c(1e-3, 20), tol = 1e-8)$root
}
NG <- sort(unique(c(exp(seq(log(2), log(200), length.out = 241)), 2:10)))
CV <- do.call(rbind, lapply(seq_len(nrow(V)), function(i)
  data.frame(tissue = V$tissue[i], cell_type = V$cell_type[i], comparisons = V$comparisons[i], n = NG,
             fc = 2^vapply(NG, function(n) lfc_detectable(n, V$sigma[i], V$d0[i], ALPHA), 1))))
wt(transform(CV, n = signif(n, 6), fc = signif(fc, 6)), "power_curve.tsv")
CS <- do.call(rbind, lapply(split(CV[CV$comparisons >= 2, ], ~ tissue + n, drop = TRUE), function(z)
  data.frame(tissue = z$tissue[1], n = z$n[1], cell_types = nrow(z), fc_median = median(z$fc),
             fc_q25 = unname(quantile(z$fc, 0.25)), fc_q75 = unname(quantile(z$fc, 0.75)))))
CS <- CS[order(CS$tissue, CS$n), ]
wt(transform(CS, n = signif(n, 6), fc_median = signif(fc_median, 6), fc_q25 = signif(fc_q25, 6), fc_q75 = signif(fc_q75, 6)),
   "power_curve_summary.tsv")
# per main comparison (the points of panel A): over its DE cell types, the median and quartiles of the detectable fold change
# (2^median MDE of each fit) and the median equivalent donors per group n_eq = 2 / (1/n1 + 1/n0), the balanced group size with
# the same standard error (each fit's own units); the curve's prediction at n_eq (median over the tissue's cell types fitted in
# >= 2 comparisons, balanced, df = 2 n_eq - 2 + d0, as the curve) and the ratio observed / predicted on the log2 scale (MDE);
# distal airway and BAL have no curve
FT$n_eq <- 2 / (1 / FT$n_case + 1 / FT$n_control)
PT <- do.call(rbind, lapply(CM$comparison, function(cmp) {
  x <- FT[FT$comparison == cmp, ]; tis <- x$tissue[1]; ne <- median(x$n_eq)
  W <- V[V$tissue == tis & V$comparisons >= 2, ]
  pr <- if (nrow(W)) 2^mapply(function(s, d) lfc_detectable(ne, s, d, ALPHA), W$sigma, W$d0) else NA
  data.frame(comparison = cmp, tissue = tis, group = x$group[1], cell_types = nrow(x), n_eq = ne,
             fc_median = median(x$fc_median), fc_q25 = unname(quantile(x$fc_median, 0.25)), fc_q75 = unname(quantile(x$fc_median, 0.75)),
             fc_predicted = if (nrow(W)) median(pr) else NA, fc_predicted_q25 = if (nrow(W)) unname(quantile(pr, 0.25)) else NA,
             fc_predicted_q75 = if (nrow(W)) unname(quantile(pr, 0.75)) else NA)
}))
PT$ratio <- log2(PT$fc_median) / log2(PT$fc_predicted)
PT$in_band <- ifelse(is.na(PT$fc_predicted), NA, PT$fc_median >= PT$fc_predicted_q25 & PT$fc_median <= PT$fc_predicted_q75)
wt(transform(PT, n_eq = round(n_eq, 4), fc_median = signif(fc_median, 6), fc_q25 = signif(fc_q25, 6), fc_q75 = signif(fc_q75, 6),
             fc_predicted = signif(fc_predicted, 6), fc_predicted_q25 = signif(fc_predicted_q25, 6),
             fc_predicted_q75 = signif(fc_predicted_q75, 6), ratio = round(ratio, 4)), "power_curve_check.tsv")

# ---- 3. figure
TC <- c(parenchyma = COL_PARENCHYMA, distal_airway = COL_AIRWAY, bal = COL_BAL, blood = COL_BLOOD)
M <- PT; M$n <- M$n_eq; M$fc <- M$fc_median
M$key <- paste0(TISSUE_WORD[M$tissue], ", ", tolower(substr(GROUP_WORD[M$group], 1, 1)), substring(GROUP_WORD[M$group], 2))
KO <- unique(M[order(match(M$tissue, names(TISSUE_WORD)), match(M$group, GROUP_ORDER)), c("key", "tissue", "group")])
M$key <- factor(M$key, levels = KO$key)
CS$tis <- factor(TISSUE_WORD[CS$tissue], levels = TISSUE_WORD[c("parenchyma", "blood")])
CC <- setNames(TC[c("parenchyma", "blood")], levels(CS$tis))
xb <- c(2, max(M$n) * 1.1); CS <- CS[CS$n <= xb[2], ]
YMAX <- max(M$fc_q75, CS$fc_q75) * 1.03                        # the points' bars and the bands
YB <- c(1.25, 1.5, 2, 3, 4, 8, 16, 32, 64, 128); YB <- YB[YB <= YMAX]
crv <- unlist(lapply(levels(CS$tis), function(cm) list(              # curves in fixed colours, so the colour and fill
  geom_ribbon(data = CS[CS$tis == cm, ], aes(n, ymin = fc_q25, ymax = fc_q75), fill = CC[[cm]], alpha = 0.2, colour = NA),
  geom_line(data = CS[CS$tis == cm, ], aes(n, fc_median, linetype = cm), colour = CC[[cm]], linewidth = 0.6))), recursive = FALSE)
gp <- guide_legend(ncol = 1, order = 1, override.aes = list(size = 1.6))
pA <- ggplot() + crv +                                                 # scales belong to the points' legend
  geom_linerange(data = M, aes(n, ymin = fc_q25, ymax = fc_q75, colour = key), linewidth = 0.35, show.legend = FALSE) +
  geom_point(data = M, aes(n, fc, shape = key, colour = key, fill = key), size = 1.6, stroke = 0.3) +
  scale_shape_manual(values = setNames(GROUP_SHAPES[KO$group], KO$key), name = NULL) +
  scale_colour_manual(values = setNames(TC[KO$tissue], KO$key), name = NULL) +
  scale_fill_manual(values = setNames(TC[KO$tissue], KO$key), name = NULL) +
  scale_linetype_manual(values = setNames(rep("solid", length(CC)), names(CC)), breaks = names(CC), name = NULL) +   # the curves'
  guides(shape = gp, colour = gp, fill = gp,                             # one key for the points, then the curves' entries,
         linetype = guide_legend(ncol = 1, order = 2, keywidth = unit(5, "mm"), override.aes = list(colour = unname(CC), linewidth = 0.6))) +   # a line in each tissue's colour
  scale_x_log10(limits = xb, breaks = c(2, 3, 4, 5, 10, 15, 20, 30), expand = c(0.01, 0)) +
  scale_y_log10(limits = c(1.25, YMAX), breaks = YB, labels = as.character, expand = c(0.02, 0)) + coord_cartesian(clip = "off") +
  labs(x = "Equivalent donors per group", y = "Detectable fold change", title = "A") + theme_nature() +
  theme(panel.grid.major = element_line(colour = COL_GRID, linewidth = 0.25), panel.grid.minor = element_blank(),
        plot.title.position = "plot", legend.position = "bottom", legend.justification = "left", legend.box = "vertical", legend.box.just = "left",
        legend.text = element_text(size = BASE_SIZE - 1), legend.key.size = unit(3, "mm"), legend.key.spacing.y = unit(0.3, "mm"), legend.margin = margin(0, 0, 0, 0))
# B: per cell type fitted in >= 2 comparisons of the tissue, donors per group for a 2-fold change for the median gene; blocks by
# tissue, fewest at the top; bars with a rounded end (rbar() turned on its side), the value at the end
B <- N[N$comparisons >= 2, ]; B$v <- B$n_per_group_fc2
stopifnot(!anyNA(B$v), setequal(unique(B$tissue), c("parenchyma", "blood")))
XM <- max(B$v) * 1.12
pBc <- function(tis, last) {
  x <- B[B$tissue == tis, ]; x <- x[order(x$v, x$cell_type), ]; x$y <- rev(seq_len(nrow(x)))
  ry <- 0.35; rx <- 0.012 * XM
  P <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) { m <- rbar(x$y[i] - ry, x$y[i] + ry, 0, x$v[i], ry, rx)
    data.frame(id = i, x = m[, 2], y = m[, 1]) }))
  ggplot() + geom_polygon(data = P, aes(x, y, group = id), fill = TC[[tis]], colour = NA) +
    geom_text(data = x, aes(v + 0.01 * XM, y, label = v), hjust = 0, size = FS / .pt, family = FONT_FAMILY, colour = COL_INK) +
    scale_y_continuous(breaks = x$y, labels = x$cell_type, expand = c(0, 0.6)) +
    scale_x_continuous(limits = c(0, XM), expand = c(0, 0)) +
    labs(x = if (last) "Donors per group for a 2-fold change" else NULL, y = NULL, subtitle = TISSUE_WORD[[tis]],
         title = if (!last) "B" else NULL) + theme_nature() +
    theme(panel.grid = element_blank(), plot.subtitle = element_text(size = BASE_SIZE, face = "bold"), axis.text.y = element_text(size = FS),
          plot.title.position = "plot", axis.text.x = if (last) element_text() else element_blank(),
          axis.ticks.x = if (last) element_line() else element_blank(), axis.line.x = if (last) element_line() else element_blank())
}
np <- sum(B$tissue == "parenchyma"); nb <- sum(B$tissue == "blood")
pB <- pBc("parenchyma", FALSE) / pBc("blood", TRUE) + plot_layout(heights = c(np, nb))
p <- (pA | plot_spacer() | pB) + plot_layout(widths = c(1.35, 0.06, 1))
H <- Sys.getenv("POWER_HEIGHT", "165")
save_nature_fig(p, file.path(OUTF, "figure_power.pdf"), height = as.numeric(H) / 25.4)
cat("written:", PW, "and figure_power.pdf | alpha", round(ALPHA, 5), "| y cap", YMAX, "\n")
}

# =============================================================================
# prisma -- Supplementary Figure S1, the PRISMA 2020 flow of the search:
#   - identification: PubMed and Europe PMC per search round, and the data repositories;
#   - after the audited studies: the studies not reanalysed by first failing criterion of the reanalysis tier, the
#     studies with data for reanalysis, and the cohorts reanalysed by tissue, in the database column with their side boxes.
# Output: manuscript/figures/figure_prisma.pdf
# =============================================================================
fig_prisma <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures"); dir.create(OUTF, showWarnings = FALSE, recursive = TRUE)
REVIEW <- file.path(PROJECT_ROOT, "pipeline_py", "inputs", "review")
rd <- function(f) read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character(0))

# PRISMA 2020 flow, black and white: database and other-method columns, exclusions to the side with their reasons
# (reason codes of flow.tsv, summed over the first and revised searches), ending in the two sets: the audited studies
# and the reanalysed cohorts, with the PRISMA phases (identification, screening, included) as bars on the left. Units
# are mm; each box is sized to its own wrapped text, with rounded corners.
F <- rd(file.path(REVIEW, "flow.tsv")); F$step <- trimws(F$step)
r0 <- grep("^revised search", F$step)[1]; r1 <- grep("^audit tier, all sources", F$step)[1]
F$part <- ifelse(seq_len(nrow(F)) >= r0 & seq_len(nrow(F)) < r1, "revised", "first")
n <- function(step, part = "first") { k <- which(F$step == step & F$part == part); if (length(k) != 1) stop("flow step: ", step); F$n[k] }
dt <- function(step, part = "first") F$detail[F$step == step & F$part == part]
codes <- function(...) {                                   # "E1 66; E2a 58" over several steps -> summed by code
  x <- unlist(strsplit(c(...), ";\\s*")); x <- x[grepl("^\\S+ \\d+$", x)]
  tapply(as.integer(sub("^\\S+ ", "", x)), sub(" .*$", "", x), sum)
}
REASON <- c(E1 = "not an original peer-reviewed article",   # E1 also covers preprints
            E2a = "animal only", E2b = "in vitro only", E3 = "no single-cell data",
            E4 = "no COPD group", E5 = "no COPD vs control", E6 = "other tissue", E7 = "duplicate report",
            D1 = "not human", D2 = "no single-cell data", D3 = "no COPD samples", D4 = "not a data deposit", D5 = "duplicate record",
            D6 = "cultured only", reanalysis = "reanalysis only",
            E2 = "animal or in vitro only", other = "other")      # E2, other: the title and abstract box, E2a + E2b and E5 + E6
fm <- function(x) format(x, big.mark = ",", trim = TRUE)
nn <- function(x) sprintf("(n~=~%s)", fm(x))                   # ~ keeps a count on one line when wrapping
reasons <- function(cc) { cc <- cc[order(-cc, names(cc))]; sprintf("  %s %s", REASON[names(cc)], vapply(cc, nn, "")) }
db_first <- n("records after merging PubMed and Europe PMC by PMID"); db_rev <- n("revised-search records after merging", "revised")
# identification per source (PRISMA 2020): PubMed and Europe PMC records of both searches before any merging; the
# records found by both (merged by PMID) are counted with the duplicates removed
pm <- n("identified: PubMed (free text and MeSH, union)") + n("revised search 2026-10-10: PubMed (union)", "revised")
ep <- n("identified: Europe PMC") + n("revised search 2026-10-10: Europe PMC", "revised")
ovl <- pm + ep - db_first - db_rev                                  # PubMed-Europe PMC overlap within each search
dup <- ovl + n("duplicates removed") + n("already in the first search", "revised") + n("duplicates within the revised search", "revised")
# repository records per repository, the NGDC indexes (BioProject, GSA, GSA-Human) as one
rp <- trimws(unlist(strsplit(dt("identified: data repositories (records)"), ";"))); stopifnot(all(grepl("^.+ \\d+$", rp)))
rp <- tapply(as.integer(sub("^.* ", "", rp)), sub("^NGDC .*$", "NGDC", sub(" \\d+$", "", rp)), sum)
rp <- rp[order(-rp, names(rp))]; stopifnot(length(rp) == 9, sum(rp) == n("repository records screened"))
scr <- n("records screened on title and abstract") + n("new records screened on title and abstract", "revised")
ta <- codes(dt("excluded on title and abstract"), dt("excluded on title and abstract", "revised"))
re_ta <- n("reanalyses of others' data, listed separately (title and abstract)") +
         n("reanalyses of others' data, listed separately (title and abstract)", "revised")
ft <- n("full texts assessed (database records)") + n("full texts assessed", "revised")
ftx <- codes(dt("excluded on full text (database records)"), dt("excluded on full text", "revised"))
re_ft <- n("reanalyses of others' data, listed separately (full text)") + n("reanalyses of others' data, listed separately (full text)", "revised")
au_db <- n("audit tier from the database search") + n("audit tier added", "revised")
stopifnot(pm + ep - dup == scr, scr - sum(ta) - re_ta == ft, ft - sum(ftx) - re_ft == au_db,
          sum(ta) == n("excluded on title and abstract") + n("excluded on title and abstract", "revised"))
rx <- codes(dt("repository records excluded")); stopifnot(sum(rx) == n("repository records excluded"))
ot <- n("publications from other methods assessed in full text"); au_ot <- n("audit tier"); otx <- codes(dt("excluded or reanalysis"))
stopifnot(au_db + au_ot == n("audit tier, all sources (study reports)"), sum(otx) == ot - au_ot)
AS <- read_analysis_set(); unpub <- toupper(rd(file.path(REVIEW, "refs_manual.tsv"))$key)
n_pub <- sum(!toupper(AS$dataset) %in% unpub)
# repository datasets linked to publications outside the literature set: which publications were assessed (the 'other
# methods' records of screening.tsv, matched by PMID or DOI); datasets whose only link is a consortium paper reach none
SCR <- rd(file.path(REVIEW, "screening.tsv")); ids <- function(x) { v <- trimws(unlist(strsplit(x, ";"))); v[nzchar(v)] }
RD <- SCR[SCR$source_type == "repository" & SCR$decision == "dataset", ]
RO <- RD[RD$linked_record_id == "" & (nzchar(RD$linked_pmid) | nzchar(RD$linked_doi)), ]
OT <- SCR[SCR$source_type == "other" & SCR$decision != "duplicate", ]   # a duplicate: the study came in from the databases
links <- function(D) lapply(seq_len(nrow(D)), function(i) { p <- c(ids(D$linked_pmid[i]), tolower(ids(D$linked_doi[i])))
  OT$record_id[OT$pmid %in% p | tolower(OT$doi) %in% p] })
hit <- links(RO); n_ro_pub <- sum(lengths(hit) > 0); n_ro_cons <- sum(lengths(hit) == 0)
pubrec <- unique(unlist(links(RD)))   # every other-methods publication, also those of datasets linked to a database record
stopifnot(nrow(RO) == n("with a publication not in the literature set"), length(pubrec) == ot, n_ro_pub + n_ro_cons == nrow(RO))
# repository datasets that reach no publication assessed in full text: without a publication (reanalysed, or the
# reanalysis criterion they fail) and citing only a consortium paper (excluded)
NQ <- read.delim(file.path(REVIEW, "repository_dataset_outcomes.tsv"), comment.char = "#", colClasses = "character")
NP <- NQ[NQ$group == "without a publication", ]; NC <- NQ[NQ$group == "consortium paper only", ]
npx <- table(NP$outcome[NP$outcome != "reanalysed"]); ncx <- table(NC$outcome)
stopifnot(nrow(NP) == n("with no publication found"), nrow(NP) - sum(npx) == nrow(AS) - n_pub,
          sum(NP$outcome == "reanalysed") == nrow(AS) - n_pub,
          setequal(NC$accession, RO$accession[lengths(hit) == 0]), !any(NC$outcome == "reanalysed"), sum(ncx) == n_ro_cons)

# each box is sized to its own text, wrapped to its column's width and measured with the font
PAD <- FLOW_PAD; FS <- BASE_SIZE; GAPX <- FLOW_GAPX; GAPY <- FLOW_GAPY
grDevices::cairo_pdf(tempfile(fileext = ".pdf")); on.exit(grDevices::dev.off(), add = TRUE)
txtw <- function(l, face = "plain") grid::convertWidth(grid::grobWidth(grid::textGrob(l, gp = grid::gpar(fontsize = FS, fontfamily = FONT_FAMILY,
  fontface = face))), "mm", valueOnly = TRUE)
LH <- grid::convertHeight(grid::unit(FS * 0.95 * 1.2, "points"), "mm", valueOnly = TRUE)
B <- list(); add <- function(id, col, row, lines) B[[id]] <<- list(col = col, row = row, title = lines[1],
  it = substring(lines[-1], 3), items = length(lines) > 1)
pm1 <- n("identified: PubMed (free text and MeSH, union)"); ep1 <- n("identified: Europe PMC")
pm2 <- n("revised search 2026-10-10: PubMed (union)", "revised"); ep2 <- n("revised search 2026-10-10: Europe PMC", "revised")
stopifnot(pm1 + pm2 == pm, ep1 + ep2 == ep)
add("L1", "L", 1, c(sprintf("Records identified from databases %s:", nn(pm + ep)),
                    sprintf("  Initial search: PubMed %s, Europe PMC %s", nn(pm1), nn(ep1)),
                    sprintf("  Revised search: PubMed %s, Europe PMC %s", nn(pm2), nn(ep2))))
# records removed before screening (PRISMA 2020): duplicates of the same report (the PubMed and Europe PMC records
# merged by PMID, the same record retrieved again by the revised search, the same DOI, or the same title in the same
# kind of source) and other versions of a study already in the set (a preprint and its published article, or one
# preprint on two servers), classified from the deduplication of records.tsv and records_v2.tsv
RC1 <- read.delim(file.path(REVIEW, "records.tsv"), colClasses = "character", quote = "", na.strings = character(0))
RC2 <- read.delim(file.path(REVIEW, "records_v2.tsv"), colClasses = "character", quote = "", na.strings = character(0))
RCA <- rbind(RC1[, c("record_id", "journal_or_server", "is_preprint")], RC2[!RC2$record_id %in% RC1$record_id, c("record_id", "journal_or_server", "is_preprint")])
isprep <- function(id) { k <- match(id, RCA$record_id); stopifnot(!anyNA(k))
  RCA$is_preprint[k] == "True" | grepl("rxiv|research square|preprint", RCA$journal_or_server[k], ignore.case = TRUE) }
server <- function(id) tolower(substr(RCA$journal_or_server[match(id, RCA$record_id)], 1, 12))
version <- function(D) D$dedup_rule == "preprint of a record in the set" |
  (D$dedup_rule == "same title" & (isprep(D$record_id) != isprep(D$dup_of) | (isprep(D$record_id) & server(D$record_id) != server(D$dup_of))))
D1 <- RC1[RC1$dup_of != "", ]; stopifnot(nrow(D1) == n("duplicates removed"))
D2 <- RC2[RC2$in_search1 == "" & RC2$dup_of != "", ]; stopifnot(nrow(D2) == n("duplicates within the revised search", "revised"))
O2 <- RC2[RC2$in_search1 != "", ]; stopifnot(nrow(O2) == n("already in the first search", "revised"))
ver <- sum(version(D1)) + sum(version(D2)) + sum(!O2$record_id %in% RC1$record_id)   # a record of the first search under another ID: another version
stopifnot(all(O2$in_search1[O2$record_id %in% RC1$record_id] == O2$record_id[O2$record_id %in% RC1$record_id]))
add("S1", "LS", 1, c(sprintf("Records removed before screening %s:", nn(dup)), sprintf("  duplicate records %s", nn(dup - ver)),
                     sprintf("  other versions of a study in the set %s", nn(ver))))
add("L2", "L", 2, sprintf("Records screened %s", nn(scr)))
# reasons on title and abstract: animal and in vitro only together, no COPD vs control and other tissue as "other", the rest
# by code as in the full-text box and Supplementary Table S2
tag <- c(E1 = "E1", E2a = "E2", E2b = "E2", E3 = "E3", E4 = "E4", E5 = "other", E6 = "other")
stopifnot(all(names(ta) %in% names(tag)))
tac <- c(tapply(as.integer(ta), tag[names(ta)], sum), reanalysis = re_ta)
tac <- tac[order(-tac, names(tac) == "other")]; tac <- c(tac[names(tac) != "other"], tac[names(tac) == "other"])
stopifnot(sum(tac) == sum(ta) + re_ta)
add("S2", "LS", 2, c(sprintf("Records excluded %s:", nn(sum(tac))), sprintf("  %s %s", REASON[names(tac)], vapply(tac, nn, ""))))
add("L3", "L", 3, sprintf("Full texts assessed %s", nn(ft)))
add("S3", "LS", 3, c(sprintf("Full texts excluded %s:", nn(sum(ftx) + re_ft)), reasons(c(ftx, reanalysis = re_ft))))
add("L4", "L", 4, sprintf("Studies included from databases %s", nn(au_db)))
add("R1", "R", 1, c(sprintf("Records identified from data repositories %s:", nn(sum(rp))), sprintf("  %s %s", names(rp), vapply(rp, nn, ""))))
add("T1", "RS", 1.5, c(sprintf("Records excluded %s:", nn(sum(rx))), reasons(rx)))                # screening: a branch of the R1 -> R2 arrow
add("R2", "R", 2, c(sprintf("Datasets with COPD single-cell data %s:", nn(n("repository datasets with COPD single-cell data"))),
                    sprintf("  linked to database records %s", nn(n("linked to a record in the literature set"))),
                    sprintf("  linked to other publications %s", nn(n_ro_pub)),
                    sprintf("  citing only a consortium paper %s", nn(n_ro_cons)),
                    sprintf("  without a publication %s", nn(n("with no publication found")))))
# every repository dataset excluded (consortium paper only, or without a publication and failing a criterion): one box
# beside the datasets, fed by one arrow from their box
xx <- c(ncx, npx); names(xx) <- vs_label(names(xx)); xx <- tapply(as.integer(xx), names(xx), sum); xx <- xx[order(-xx, names(xx))]
stopifnot(sum(xx) == n_ro_cons + nrow(NP) - (nrow(AS) - n_pub))
add("T2", "RS", 2, c(sprintf("Datasets excluded %s:", nn(sum(xx))), sprintf("  %s %s", names(xx), vapply(xx, nn, ""))))
add("R3", "R", 3, sprintf("Publications assessed in full text %s", nn(ot)))
add("T3", "RS", 3, c(sprintf("Publications excluded %s:", nn(ot - au_ot)), reasons(otx)))
add("R4", "R", 4, sprintf("Studies included from other methods %s", nn(au_ot)))
add("E1", "L", 5, sprintf("Studies audited %s", nn(n("audit tier, all sources (study reports)"))))
NOPUB_IN <- nrow(AS) - n_pub                                      # cohorts without a publication
stopifnot(NOPUB_IN == 0)                                          # the path from datasets without a publication is not drawn
# audited studies to cohorts: the studies whose data fail the reanalysis tier, by first failing criterion
# (screening.tsv first_failing_criterion), the studies with data for reanalysis, those reusing the deposit of a
# reanalysed cohort (no cohort of their own in cohorts.tsv) and the cohorts by tissue, in the order of Table 1
AU <- SCR[SCR$tier != "", ]; stopifnot(nrow(AU) == n("audit tier, all sources (study reports)"))
ff <- AU$first_failing_criterion[AU$tier == "audit"]; stopifnot(!any(ff %in% c("", "NA")), all(AU$first_failing_criterion[AU$tier != "audit"] %in% c("", "NA")))
# reanalysis criteria in the protocol's order (5 open data, 6 cells not selected, 7 same-study controls and >= 3 donors)
CRIT <- c("open data" = "data not open", "not sorted" = "cells selected by markers", "same-study controls" = "no same-study controls",
          ">= 3 donors per group" = "fewer than 3 donors per group")
fk <- sub("^(open data|same-study controls|>= 3 donors per group|not sorted).*$", "\\1", sub("^not selected", "not sorted", ff)); stopifnot(all(fk %in% names(CRIT)))
fc <- table(factor(fk, levels = names(CRIT))); fc <- setNames(as.integer(fc), CRIT[names(fc)]); fc <- fc[fc > 0]   # a criterion no study fails first is not listed
nre <- sum(AU$tier != "audit"); stopifnot(nre == n("reanalysis tier"), sum(fc) + nre == nrow(AU))
CO <- read.delim(file.path(REVIEW, "cohorts.tsv"), comment.char = "#", colClasses = "character")
REC <- c(Bui2021 = "PMID:33106805", Kaur2026 = "OTHER:kaur2026")   # screening record of the study
crec <- ifelse(CO$cohort %in% names(REC), REC[CO$cohort], SCR$record_id[match(CO$pmid, SCR$pmid)])
RU <- AU[AU$tier != "audit" & !AU$record_id %in% crec, ]
stopifnot(setequal(CO$cohort, AS$dataset), all(crec %in% AU$record_id[AU$tier != "audit"]), nre - nrow(RU) == nrow(AS))
TIS <- c(parenchyma = "parenchyma", distal = "distal airway", bal = "BAL", blood = "blood")   # order of the tissues
tis <- table(factor(TIS[tolower(sub(" .*$", "", AS$tissue))], levels = TIS)); stopifnot(sum(tis) == nrow(AS))
ry <- function(x) sub("^(\\S+) ((19|20)\\d\\d).*$", "\\1 \\2", x)
add("S5", "LS", 5.5, c(sprintf("Studies not reanalysed %s:", nn(sum(fc))), sprintf("  %s %s", names(fc), vapply(fc, nn, ""))))
add("F1", "L", 6, sprintf("Studies with data for reanalysis %s", nn(nre)))
if (nrow(RU)) add("S6", "LS", 6, c(sprintf("Studies reusing data from another study %s:", nn(nrow(RU))), sprintf("  %s", ry(RU$study_label))))
add("G1", "L", 7, c(sprintf("Cohorts reanalysed %s:", nn(nrow(AS))), sprintf("  %s %s", names(tis), vapply(as.integer(tis), nn, ""))))
# box text for a given column width. A title takes one line when it fits, else its text whole on the first line and
# the count on the second; a text too long for one line wraps at word boundaries with the count tied to its last word
# ("~" is a non-breaking space), so a title never takes more than two lines unless the column is too narrow. Boxes that
# list items have a bold title and each item after a bullet, wrapped the same way with continuation lines aligned
BUL <- "\u2022 "; untie <- function(x) gsub("~", " ", x, fixed = TRUE); tie <- function(x) gsub("(^|[ ~])([[:alnum:]]{1,2}) ", "\\1\\2~", gsub(" (n~", "~(n~", x, fixed = TRUE), perl = TRUE)   # every count kept with its word (two counts per search-round item); a short word (up to 2 characters: no, vs, of, a, in, or a digit) kept with the next, so no line ends on one
fits <- function(x, avail, face = "plain") txtw(untie(x), face) <= avail + 1e-6
wrapw <- function(x, avail, face = "plain", first = "", cont = "") { tk <- strsplit(x, " ", fixed = TRUE)[[1]]; tl <- paste0(first, tk[1])
  for (w in tk[-1]) { k <- length(tl); if (fits(paste(tl[k], w), avail, face)) tl[k] <- paste(tl[k], w) else tl <- c(tl, paste0(cont, w)) }
  untie(tl) }
wraptitle <- function(ti, avail, fc) { k0 <- regexpr(" (n~", ti, fixed = TRUE)
  if (fits(ti, avail, fc) || k0 < 0) return(untie(ti))
  if (fits(substring(ti, 1, k0 - 1), avail, fc)) return(untie(c(substring(ti, 1, k0 - 1), substring(ti, k0 + 1))))
  wrapw(tie(ti), avail, fc) }
boxlines <- function(b, cw) { fc <- if (b$items) "bold" else "plain"
  c(wraptitle(b$title, cw - 2 * PAD, fc), unlist(lapply(b$it, function(x) wrapw(tie(x), cw - 2 * PAD, first = paste0(" ", BUL), cont = "   ")))) }
ntitle <- function(b, cw) length(wraptitle(b$title, cw - 2 * PAD, if (b$items) "bold" else "plain"))
incol <- function(cl) Filter(function(b) b$col == cl, B)
# side boxes on rows below the last row of the repository column have nothing to their right: they are left out of the
# side-column width (incolw) and take the width up to the figure's right edge (below)
lastR <- max(vapply(Filter(function(b) b$col %in% c("R", "RS"), B), `[[`, 1, "row"))
FREE <- names(Filter(function(b) b$col == "LS" && b$row > lastR, B))
incolw <- function(cl) Filter(function(b) b$col == cl, B[setdiff(names(B), FREE)])
natural <- function(cl) max(unlist(lapply(incolw(cl), function(b)
  c(txtw(untie(b$title), if (b$items) "bold" else "plain"), vapply(b$it, function(x) txtw(paste0(" ", BUL, untie(x))), 1))))) + 2 * PAD
GRID <- seq(20, 80, 0.2)
# main columns take the smallest width with their items on one line and each title's text whole on its first line (the
# count below when the title wraps); the side columns share what remains of 180 mm, split where the side boxes take the
# fewest lines in all (ties: the middle split)
pref <- function(b) { fc <- if (b$items) "bold" else "plain"; k0 <- regexpr(" (n~", b$title, fixed = TRUE)
  ceiling((txtw(untie(if (k0 > 0) substring(b$title, 1, k0 - 1) else b$title), fc) + 2 * PAD) * 5) / 5 }
CW <- c(L = NA, LS = NA, R = NA, RS = NA)
# (the two search-round items of the identification box are left out of the width and wrap onto a second line, as side
# box items may; checked below that each takes at most two lines)
WRAPIT <- "L1"
# the title of the repository identification box may wrap within its text, freeing width for the side columns
WRAPTI <- "R1"
for (cl in c("L", "R")) CW[[cl]] <- max(unlist(lapply(names(incol(cl)), function(id) { b <- B[[id]]
  c(if (!id %in% WRAPTI) pref(b), if (!id %in% WRAPIT) vapply(b$it, function(x) txtw(paste0(" ", BUL, untie(x))), 1) + 2 * PAD) })))
half <- function(x) { h <- strsplit(untie(x), ", ", fixed = TRUE)[[1]]; c(paste0(h[1], ","), paste(h[-1], collapse = ", ")) }
CW[["L"]] <- max(CW[["L"]], unlist(lapply(B[["L1"]]$it, function(x) { h <- half(x)
  max(txtw(paste0(" ", BUL, h[1])), txtw(paste0("   ", h[2]))) + 2 * PAD })))   # each round item on two lines, split after its first comma
l1 <- boxlines(B[["L1"]], CW[["L"]]); stopifnot(all(table(cumsum(startsWith(l1[-1], paste0(" ", BUL)))) <= 2))
BW <- FLOW_BAR_W; BG <- FLOW_BAR_GAP; XR <- if (NOPUB_IN > 0) 3 else 1                  # phase bars; right margin beyond the boxes
nl <- function(cl, cw) sum(vapply(incolw(cl), function(b) length(boxlines(b, cw)), 1))
# a side column fits when no title or item takes more than two lines and no line runs past the box; among the splits
# that fit, the one with the fewest lines in all is chosen
ok <- function(cl, cw) all(vapply(incolw(cl), function(b) { l <- boxlines(b, cw); fc <- if (b$items) "bold" else "plain"
  nt <- if (b$items) which(startsWith(l, paste0(" ", BUL)))[1] - 1 else length(l)
  nt <= 2 && all(table(cumsum(startsWith(l[-seq_len(nt)], paste0(" ", BUL)))) <= 2) &&
    max(vapply(l[seq_len(nt)], txtw, 1, face = fc), vapply(l[-seq_len(nt)], txtw, 1)) <= cw - 2 * PAD + 1e-6 }, TRUE))
sidefit <- function(CW) { side <- 180 - 0.05 - (3 * GAPX + 1 + XR + 2 + BG + BW) - CW[["L"]] - CW[["R"]]
  rs <- c(GRID, natural("RS"), side - natural("LS")); rs <- sort(unique(rs[rs <= min(natural("RS"), side - 20) & rs >= side - natural("LS")]))
  rs <- rs[vapply(rs, function(w) ok("RS", w) && ok("LS", side - w), TRUE)]; if (!length(rs)) return(NULL)
  # the split with the fewest wrapped items on both sides, then the fewest titles split (ties: the repository side
  # narrower); items never break after a short word
  wr <- function(cl, w) { it <- 0; ti <- 0; for (b in incolw(cl)) { l <- boxlines(b, w)
    nt <- if (b$items) which(startsWith(l, paste0(" ", BUL)))[1] - 1 else length(l); ti <- ti + (nt > 1)
    it <- it + sum(!startsWith(l[-seq_len(nt)], paste0(" ", BUL))) }; c(it, ti) }
  W <- t(vapply(rs, function(w) wr("RS", w) + wr("LS", side - w), c(0, 0))); k <- order(W[, 1], W[, 2], rs)[1]; rs <- rs[k]
  CW[["RS"]] <- rs[ceiling(length(rs) / 2)]; CW[["LS"]] <- min(natural("LS"), side - CW[["RS"]]); CW }
stopifnot(!is.null(sidefit(CW)))
CW <- sidefit(CW)
for (id in names(B)) { b <- B[[id]]; l <- boxlines(b, CW[[b$col]])
  nt <- if (b$items) which(startsWith(l, paste0(" ", BUL)))[1] - 1 else length(l)
  B[[id]]$lines <- l; B[[id]]$w <- max(c(vapply(l[seq_len(nt)], txtw, 1, face = if (b$items) "bold" else "plain"), vapply(l[-seq_len(nt)], txtw, 1))) + 2 * PAD
  B[[id]]$h <- length(l) * LH + 2 * PAD }
colw <- function(cl) max(vapply(incolw(cl), `[[`, 1, "w"))
X0 <- c(L = 0); X0["LS"] <- colw("L") + GAPX; X0["R"] <- X0[["LS"]] + colw("LS") + GAPX + 1; X0["RS"] <- X0[["R"]] + colw("R") + GAPX
for (id in FREE) { b <- B[[id]]; l <- boxlines(b, X0[["RS"]] + colw("RS") - X0[["LS"]])   # up to the right edge
  nt <- if (b$items) which(startsWith(l, paste0(" ", BUL)))[1] - 1 else length(l)
  B[[id]]$lines <- l; B[[id]]$w <- max(c(vapply(l[seq_len(nt)], txtw, 1, face = if (b$items) "bold" else "plain"), vapply(l[-seq_len(nt)], txtw, 1))) + 2 * PAD
  B[[id]]$h <- length(l) * LH + 2 * PAD }
# main-column boxes are centred on their column axis and every row's boxes on the row's centre line, so that arrows
# run straight from the midpoint of one box side to the midpoint of the other. Rows fall in the three PRISMA 2020
# phases, one band each across both columns; row 1.5 holds only the repository records excluded
PHASE <- c(Identification = 1, Screening = 3.5, Included = 5, Reanalysis = 7)   # last row of each phase
rowv <- vapply(B, `[[`, 1, "row"); yc <- ytop <- ybot <- numeric(0); y <- 0
PHW <- vapply(names(PHASE), txtw, 1) * 1.1 + 2 * PAD                       # bold phase label with its margins
for (r in sort(unique(rowv))) { hr <- max(vapply(B[rowv == r], `[[`, 1, "h"))
  if (r %in% PHASE && !any(rowv < r & rowv > max(c(0, PHASE[PHASE < r])))) hr <- max(hr, PHW[PHASE == r])   # a one-row phase fits its label
  yc[as.character(r)] <- y - hr / 2; ytop[as.character(r)] <- y; y <- y - hr - GAPY; ybot[as.character(r)] <- y + GAPY }
AX <- c(L = X0[["L"]] + colw("L") / 2, R = X0[["R"]] + colw("R") / 2)
D <- do.call(rbind, lapply(names(B), function(id) { b <- B[[id]]
  it <- which(startsWith(b$lines, paste0(" ", BUL))); nt <- if (length(it)) it[1] - 1 else length(b$lines)
  x0 <- if (b$col %in% names(AX)) AX[[b$col]] - b$w / 2 else X0[[b$col]]
  data.frame(id = id, col = b$col, phase = names(PHASE)[findInterval(b$row - 1e-9, c(0, PHASE))],
             x0 = x0, x1 = x0 + b$w, y1 = yc[[as.character(b$row)]] + b$h / 2, y0 = yc[[as.character(b$row)]] - b$h / 2,
             lab = paste(b$lines, collapse = "\n"), face = if (b$items) "bold" else "plain",
             # box title: the lines before the first indented item, centred; the items stay left-aligned (blank lines keep
             # the two texts on the same line grid)
             title = paste(b$lines[seq_len(nt)], collapse = "\n"),
             body = paste(c(rep("", nt), b$lines[-seq_len(nt)]), collapse = "\n")) }))
# the excluded datasets are centred on the datasets' row like every side box, fed by one arrow from the box's centre;
# the line of the datasets without a publication starts the path to the cohorts when such a cohort is analysed
ylin <- function(id, pat) { b <- B[[id]]; k <- grep(pat, b$lines)[1]; D$y1[D$id == id] - PAD - (k - 0.5) * LH }
y_nopub <- ylin("R2", "without a publication")
stopifnot(D$y1[D$id == "T2"] < D$y0[D$id == "T1"] - 1, D$y0[D$id == "T2"] > D$y1[D$id == "T3"] + 1)
g <- function(id) D[D$id == id, ]
midy <- function(id) (g(id)$y0 + g(id)$y1) / 2
seg <- function(x, y, xend, yend) data.frame(x = x, y = y, xend = xend, yend = yend)
down <- function(a, b) { x <- AX[[g(a)$col]]; seg(x, g(a)$y0, x, g(b)$y1) }
side <- function(a, b) seg(g(a)$x1, midy(a), g(b)$x0, midy(a))
A <- rbind(down("L1", "L2"), down("L2", "L3"), down("L3", "L4"), down("L4", "E1"), down("R1", "R2"), down("R2", "R3"), down("R3", "R4"),
           side("L1", "S1"), side("L2", "S2"), side("L3", "S3"), seg(AX[["R"]], midy("T1"), g("T1")$x0, midy("T1")),
           side("R3", "T3"), seg(AX[["L"]], midy("S5"), g("S5")$x0, midy("S5")), down("E1", "F1"), if ("S6" %in% D$id) side("F1", "S6"), down("F1", "G1"),
           side("R2", "T2"))
side_ids <- Filter(Negate(is.null), list(c("L1", "S1"), c("L2", "S2"), c("L3", "S3"), c("R2", "T2"), c("R3", "T3"), if ("S6" %in% D$id) c("F1", "S6")))
stopifnot(all(vapply(side_ids, function(p) abs(midy(p[1]) - midy(p[2])) < 1e-9, TRUE)))   # every side box centred on its source
# elbows with rounded corners: studies included from other methods enter the audited studies right of the database
# arrow; datasets without a publication lead to the cohorts only when such a cohort is analysed
yb <- min((g("L4")$y0 + g("E1")$y1) / 2, g("R4")$y0 - 2.5); xr <- max(D$x1) + XR
xa <- AX[["L"]] + min(8, (g("E1")$x1 - g("E1")$x0) / 2 - 3)           # entry point right of the database arrow
stopifnot(xa - AX[["L"]] >= 4)
Pa <- rpath(c(AX[["R"]], AX[["R"]], xa, xa), c(g("R4")$y0, yb, yb, g("E1")$y1))
Pb <- if (NOPUB_IN > 0) rpath(c(g("R2")$x1, xr, xr, g("E2")$x1), c(y_nopub, y_nopub, midy("E2"), midy("E2"))) else NULL
RR <- do.call(rbind, lapply(seq_len(nrow(D)), function(i) { m <- rrect(D$x0[i], D$x1[i], D$y0[i], D$y1[i]); data.frame(id = D$id[i], x = m[, 1], y = m[, 2]) }))
span <- function(cl) (min(D$x0[D$col %in% cl]) + max(D$x1[D$col %in% cl])) / 2     # centre of a column group of boxes
HD <- data.frame(x = c(span(c("L", "LS")), span(c("R", "RS"))), y = 4, lab = c("Databases", "Data repositories and other methods"))
# PRISMA 2020 phase bars on the left, each spanning the boxes of its phase, label rotated
rph <- names(PHASE)[findInterval(as.numeric(names(yc)) - 1e-9, c(0, PHASE))]     # bars span the rows of their phase
PB <- do.call(rbind, lapply(names(PHASE), function(ph) data.frame(phase = ph, y0 = min(ybot[rph == ph]), y1 = max(ytop[rph == ph]))))
stopifnot(all(PB$y0[-nrow(PB)] > PB$y1[-1]), PB$y1 - PB$y0 >= PHW[PB$phase] - 1e-9)   # bands apart, each fits its label
PR <- do.call(rbind, lapply(seq_len(nrow(PB)), function(i) { m <- rrect(-BG - BW, -BG, PB$y0[i], PB$y1[i]); data.frame(id = PB$phase[i], x = m[, 1], y = m[, 2]) }))
ar <- FLOW_ARROW
p <- ggplot() + geom_polygon(data = RR, aes(x, y, group = id), fill = COL_PAPER, colour = COL_INK, linewidth = FLOW_LW) +
  geom_polygon(data = PR, aes(x, y, group = id), fill = COL_PHASE, colour = COL_INK, linewidth = FLOW_LW) +
  geom_text(data = PB, aes(-BG - BW / 2, (y0 + y1) / 2, label = phase), angle = 90, size = FS / .pt, family = FONT_FAMILY, fontface = "bold") +
  geom_text(data = D, aes((x0 + x1) / 2, y1 - PAD, label = title, fontface = face), hjust = 0.5, vjust = 1, size = FS / .pt, family = FONT_FAMILY, lineheight = FLOW_LINEHEIGHT) +
  geom_text(data = D[D$body != gsub("[^\n]", "", D$body), ], aes(x0 + PAD, y1 - PAD, label = body), hjust = 0, vjust = 1, size = FS / .pt,
            family = FONT_FAMILY, lineheight = FLOW_LINEHEIGHT) +
  geom_text(data = HD, aes(x, y, label = lab), hjust = 0.5, size = FS / .pt, family = FONT_FAMILY, fontface = "bold") +
  geom_segment(data = A, aes(x, y, xend = xend, yend = yend), linewidth = FLOW_LW, arrow = ar) +
  geom_path(data = Pa, aes(x, y), linewidth = FLOW_LW, arrow = ar) +
  (if (!is.null(Pb)) geom_path(data = Pb, aes(x, y), linewidth = FLOW_LW, arrow = ar)) +
  coord_fixed(xlim = c(-BG - BW - 1, xr + 1), ylim = c(min(D$y0) - 1, 7), expand = FALSE) + theme_void(base_family = FONT_FAMILY)
wd <- xr + 2 + BG + BW; if (wd > 180) stop(sprintf("Fig 1 is %.0f mm wide (columns %s)", wd, paste(round(vapply(c("L", "LS", "R", "RS"), colw, 1)), collapse = ", ")))   # one plot unit = 1 mm
save_nature_fig(p, file.path(OUTF, "figure_prisma.pdf"), width = wd / 25.4, height = (8 - min(D$y0)) / 25.4)
}

# =============================================================================
# pathways -- Supplementary Figure S2: Hallmark enrichment per main comparison and cell type ("cohort" in the code below
# means a comparison).
# One block per main comparison, control vs control comparison and group meta-analysis, its name above it in bold, grouped by
# tissue and comparison under the headings of the main figures (brackets() of pipeline_py/lib/figure_groups.R); columns the cell types
# tested in that comparison (lung_order() and BL_ORDER of figure_labels.R), rows the sets significant in at least one block, white where
# adjusted p >= 0.05, NES on vik without its pale middle, a black frame around each block, column labels at 45 degrees at the
# bottom. A4 landscape pages (267 x 180 mm of drawing area), one row of blocks per page, the set names once at the left of each
# row, the blocks of each page stretched to the full drawing width, one multi-page PDF.
# Inputs: data/pipeline_py/py/tissues/<tissue>/02_integration/07_gene_sets/gsea.tsv.gz (step 07), pipeline_py/inputs/review/cohorts.tsv,
#   pipeline_py/inputs/review/screening.tsv, pipeline_py/inputs/comparisons.tsv, pipeline_py/reference/hlca_hierarchy.tsv
# Outputs: manuscript/figures/figure_pathways.pdf (A4 landscape pages); results/pathways/summary_comparisons.tsv and
#   summary_sets.tsv (counts)
# =============================================================================
fig_pathways <- function() {
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_style.R"), local = TRUE)
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_labels.R"), local = TRUE)
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
PW <- file.path(PROJECT_ROOT, "results", "pathways")   # the plotted summaries
dir.create(PW, showWarnings = FALSE, recursive = TRUE)
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)   # measurements below need a device; no Rplots.pdf in the working directory
source(file.path(PROJECT_ROOT, "pipeline_py", "lib", "figure_groups.R"), local = TRUE)   # the control vs control group and the meta-analysis ids

# ---- blocks: the main comparisons, the two control vs control comparisons as a group after the explant group, and each group
# meta-analysis (step 07 on its Wald z) as a "Meta-analysis" block at the end of its group; labels (figure_labels.R, figure_groups.R),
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

# ---- columns: the cell types tested in each cohort (lung_order() and BL_ORDER of figure_labels.R)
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
FIG_FILE <- file.path(OUTF, "figure_pathways.pdf")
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
}

# =============================================================================
# Run: the figures named on the command line, all of them by default
# =============================================================================
FIGURES <- list(audit = fig_audit, atlas = fig_atlas, composition = fig_composition, genes = fig_genes, gene_sets = fig_gene_sets,
                power = fig_power, prisma = fig_prisma, pathways = fig_pathways)
wanted <- commandArgs(trailingOnly = TRUE)
if (length(bad <- setdiff(wanted, names(FIGURES)))) stop("unknown figure: ", paste(bad, collapse = ", "), "; the figures are ", paste(names(FIGURES), collapse = ", "))
for (name in if (length(wanted)) unique(wanted) else names(FIGURES)) {
  log_msg("figure ", name)
  graphics.off(); pdf(NULL)   # text is measured on a null device; none is left open by the figure before
  FIGURES[[name]]()
}
graphics.off()

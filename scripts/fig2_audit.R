#!/usr/bin/env Rscript
################################################################################
# fig2_audit.R -- Figure 1, the reporting and availability audit of the 32 studies:
#   - columns: 14 variables in three groups (Analysis, Clinical description, Availability); each cell the study's category
#     for the variable, on the audit ramp from the best category (darkest) to the worst (lightest); not applicable (no DE
#     test) is a blank cell; values from data/curated/audit_verified.tsv;
#   - legends: one key per set of variables with the same levels;
#   - marginal totals: studies per category of each variable on top (with the number in the best category), variables per
#     study in the best or an intermediate category on the right (the worst level not drawn);
#   - rows: ordered by hierarchical clustering of the categories (share of variables in different categories, average
#     linkage), labelled by first author and year; a mark beside each row for the studies whose data were reanalysed.
# Output: manuscript/figures/Fig2_audit.pdf
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures"); dir.create(OUTF, showWarnings = FALSE, recursive = TRUE)
REP <- file.path(PROJECT_ROOT, "results", "repro"); CUR <- file.path(PROJECT_ROOT, "data", "curated"); SS <- file.path(CUR, "study_search")
rd <- function(f) read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character(0))
who <- function(lbl) sub("^(\\S+) ((19|20)\\d\\d).*$", "\\1 \\2", lbl)
audit_long <- function() {   # the 32 studies of the review (screening.tsv tier), labels as first author and year
  scr <- rd(file.path(SS, "screening.tsv")); scr <- scr[scr$tier != "", ]
  T <- data.frame(record_id = scr$record_id, study = who(scr$study_label), tier = scr$tier, stringsAsFactors = FALSE)
  dup <- T$study %in% T$study[duplicated(T$study)]                       # two reports of one year -> a, b
  T$study[dup] <- ave(T$study[dup], T$study[dup], FUN = function(v) paste0(v, letters[seq_along(v)]))
  T
}

T <- audit_long(); stopifnot(nrow(T) == 32)
# the 14 audited variables and their verified levels (data/curated/audit_verified.tsv)
V <- read.delim(file.path(CUR, "audit_verified.tsv"), sep = "\t", quote = "", stringsAsFactors = FALSE, na.strings = character(0))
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
CO <- read.delim(file.path(CUR, "cohorts.tsv"), comment.char = "#", colClasses = "character")
scr <- rd(file.path(SS, "screening.tsv"))
REC <- c(Bui2021 = "PMID:33106805", Kaur2026 = "OTHER:kaur2026")   # screening record of the study
crec <- ifelse(CO$cohort %in% names(REC), REC[CO$cohort], scr$record_id[match(CO$pmid, scr$pmid)]); stopifnot(length(unique(crec)) == nrow(CO))
T$use <- ifelse(T$record_id %in% crec, "own", ifelse(grepl("reanalysis", T$tier), "reuse", "none"))
stopifnot(sum(T$use == "own") == nrow(CO), sum(T$use == "reuse") == 0)

th_strip <- theme(strip.text = element_text(size = BASE_SIZE - 1, face = "bold"), panel.spacing.x = unit(1, "mm"))
frame <- theme(panel.border = element_rect(fill = NA, colour = COL_INK, linewidth = FRAME_LW))   # frame_blocks for one panel row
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
save_nature_fig(p, file.path(OUTF, "Fig2_audit.pdf"), width = w / 25.4, height = h / 25.4)

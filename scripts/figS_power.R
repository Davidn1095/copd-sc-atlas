#!/usr/bin/env Rscript
################################################################################
# figS_power.R -- Figure 6: power of the donor-level limma-voom DE of step 05, per main comparison and DE cell type; nothing is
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
#   manuscript/figures/FigS_power.pdf (180 mm wide)
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "labels.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures")
PW <- file.path(PROJECT_ROOT, "results", "power"); dir.create(PW, showWarnings = FALSE, recursive = TRUE)
TIS_DIR <- file.path(PROJECT_ROOT, "data", "pipeline_py", "py", "tissues")
rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"), comment.char = cm)
FS <- BASE_SIZE - 1
pdf(NULL)
source(file.path(PROJECT_ROOT, "scripts", "lib", "fig_groups.R"))       # GROUP_WORD of BAL and blood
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
H <- Sys.getenv("FIGS_POWER_HEIGHT", "165")
save_nature_fig(p, file.path(OUTF, "FigS_power.pdf"), height = as.numeric(H) / 25.4)
cat("written:", PW, "and FigS_power.pdf | alpha", round(ALPHA, 5), "| y cap", YMAX, "\n")

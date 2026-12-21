################################################################################
# figure_style.R -- the figure style shared by every figure script: canvas, font and sizes, the colour constants and their
# meanings, the ggplot theme, saving, and the drawing helpers (heatmap block frames, rounded flow boxes and paths, label
# formatting). Sourced after functions.R (save_nature_fig logs through log_msg).
################################################################################
suppressPackageStartupMessages(library(ggplot2))

# ---- canvas ----------------------------------------------------------------
FIG_WIDTH   <- 180 / 25.4          # maximum figure width (mm -> in)
BASE_SIZE   <- 7
FONT_FAMILY <- "Helvetica"

# ---- colours ---------------------------------------------------------------
# The whole palette of the figures: Crameri's diverging 'vik' (https://www.fabiocrameri.ch/colourmaps/) wherever the
# data need colour, black and greys otherwise. Exact values from scico 1.5.0 (scico(1001, palette = "vik") at the
# positions given).
COL_INK          <- "#000000"   # lines, text, points, reference marks, the median published effect, the highlighted series
COL_MUTED        <- "#9E9E9E"   # unhighlighted series
COL_GRID         <- "grey92"    # grid lines
COL_RULE         <- "grey75"    # connecting segments (dumbbells), label leaders
COL_PAPER        <- "#FFFFFF"   # background, white gaps between tiles, open symbols
# direction and significance: hue = direction (vik blue same, vik red opposite), intensity = significance (dark
# adj. p < 0.05, light n.s.); a tie in neutral grey
COL_SAME_SIG     <- "#02397A"; COL_SAME_NS <- "#9CC3D9"; COL_OPPOSITE_SIG <- "#852206"; COL_OPPOSITE_NS <- "#E3B9A0"
COL_SAME         <- "#9CC3D9"
COL_OPPOSITE     <- "#E3B9A0"
COL_MIXED        <- "#D9CCE6"
COL_NOT_TESTABLE <- "#EEEEEE"
COL_NOT_DETECTABLE <- "grey85"   # effects below the minimum detectable effect
# audit (fig2_audit.R), one scale for every column, the blue half of vik as an ordered ramp: best, intermediate, worst
COL_AUDIT_MAIN   <- "#116496"; COL_AUDIT_ELSEWHERE <- "#7DB0C9"; COL_AUDIT_NOT_FOUND <- "#EBE5E0"   # vik 0.2, 0.35, 0.5
# a not applicable cell is left blank (COL_PAPER)
# tissues (figS_power.R): vik 0.1, 0.3, 0.7, 0.9
COL_PARENCHYMA   <- "#01397A"; COL_AIRWAY <- "#5596B7"; COL_BAL <- "#CC875F"; COL_BLOOD <- "#862206"
# groups of comparisons (figS_power.R): one filled shape per group (fill and outline the tissue colour)
GROUP_SHAPES <- c(explant_vs_organ_donor = 24, resection_vs_resection = 21, organ_donor_vs_organ_donor = 22, bronchoscopy = 23,
                  venipuncture = 25)
# replication between cohorts: Storey's pi1 from 0 to 1 on the blue half of vik (vik 0.5, 0.35, 0.2, 0.1 at pi1 0, 1/3, 2/3,
# 1); a cell below the minimum of p-values is COL_NOT_TESTABLE. Coincidence bars: greys and black only (one cohort, within one
# tissue, across tissues)
PI1_RAMP <- c("#EBE5E0", "#7DB0C9", "#116496", "#01397A")
COL_ONE_COHORT <- "grey85"; COL_WITHIN <- COL_INK; COL_ACROSS <- "#9E9E9E"
# tiles: no borders, equal tiles separated by thin white gaps
TILE_GAP <- COL_PAPER; TILE_GAP_LW <- 0.35
HEAT_KEY <- grid::unit(2.5, "mm")   # legend keys of the heatmaps, width and height
FRAME_LW <- 0.3                # black frame around each heatmap block (frame_blocks)
# data marks of the one-colour figures: vik dark blue; a highlighted series is thicker
COL_DATA         <- "#01397A"                                                                       # vik 0.1
# fig4_genes.R: counts per comparison and cell type, 1 to thousands on a log scale, on the blues of vik; a tested cell type
# with no significant gene is COL_NOT_TESTABLE's light grey, an untested one is left blank
COL_DATA_COINCIDE <- "#7DB0C9"                                                                      # vik 0.35
COUNT_RAMP <- c("#9CC3D9", "#7DB0C9", "#116496", "#01397A")
# marginal bars of fig4_genes.R: significant pairs dark grey, the inner bar of the pairs also significant in another
# comparison light grey (greys, so the bars are not read on the matrix's blue scale)
COL_BAR <- "grey30"; COL_BAR_COINCIDE <- "grey70"; COL_BAR_COINCIDE_TEXT <- COL_INK
LW_SERIES <- 0.35; LW_HIGHLIGHT <- 0.9
PANEL_BORDER <- "black"; PANEL_LW <- 0.4
# ---- legend geometry (identical on every figure) ---------------------------
LEG_W <- grid::unit(0.25, "cm"); LEG_H <- grid::unit(0.5, "cm")

# ---- theme -----------------------------------------------------------------
theme_nature <- function(base_size = BASE_SIZE, base_family = FONT_FAMILY) {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(text = element_text(family = base_family),
      plot.title    = element_text(size = base_size, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, colour = COL_INK),
      strip.text    = element_text(colour = COL_INK),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1, colour = COL_INK),
      legend.title  = element_text(size = base_size - 1),
      legend.text   = element_text(size = base_size - 1),
      legend.key.width = LEG_W, legend.key.height = LEG_H,
      panel.grid.minor = element_blank(), panel.grid.major = element_blank(),
      plot.margin = margin(2, 2, 2, 2))
}

save_nature_fig <- function(p, out, width = FIG_WIDTH, height = 8) {
  ggsave(out, p, width = width, height = height, device = cairo_pdf, bg = "white")
  log_msg("  Saved: ", out)
}

# ---- Hallmark pathway label formatting (shared abbreviations) --------------
fmt_pw <- function(x) {
  s <- sub("^HALLMARK_", "", x)
  s <- tools::toTitleCase(tolower(gsub("_", " ", s)))
  r <- c("Oxidative Phosphorylation" = "OXPHOS", "Tnfa Signaling via Nfkb" = "TNFA/NFKB",
         "Il2 Stat5 Signaling" = "IL2-STAT5", "Il6 Jak Stat3 Signaling" = "IL6-JAK-STAT3",
         "Mtorc1 Signaling" = "mTORC1", "Interferon Gamma Response" = "IFN-γ",
         "Interferon Alpha Response" = "IFN-α", "Epithelial Mesenchymal Transition" = "EMT",
         "Inflammatory Response" = "Inflammatory response")
  for (k in names(r)) s <- gsub(paste0("^", k, "$"), r[k], s)
  s
}

# thin black frame around each column of facet panels (one heatmap block), drawn on the gtable so that a block spanning
# several panel rows gets one frame; the discrete scales expand by half a tile so the frame meets the tile edges
frame_blocks <- function(p, lw = FRAME_LW) {
  g <- ggplotGrob(p); L <- g$layout[grepl("^panel", g$layout$name), ]
  for (l in sort(unique(L$l))) g <- gtable::gtable_add_grob(g, grid::rectGrob(gp = grid::gpar(fill = NA, col = COL_INK, lwd = lw * .pt)),
    t = min(L$t[L$l == l]), b = max(L$b[L$l == l]), l = l, z = Inf, clip = "off", name = paste0("frame-", l))
  wrap_elements(full = g)
}

# ---- cohort order of every figure and table that lists cohorts: tissues Parenchyma, Distal airway, BAL, Blood; within a
# tissue by publication year, then first author (data/curated/cohorts.tsv). Cohorts not in cohorts.tsv follow, sorted by name.
TISSUE_ORDER <- c("parenchyma", "distal_airway", "bal", "blood")
cohort_order <- function(x) {
  co <- utils::read.delim(file.path(PROJECT_ROOT, "data", "curated", "cohorts.tsv"), comment.char = "#", colClasses = "character",
                          quote = "", na.strings = character())
  co <- co[order(match(co$tissue, TISSUE_ORDER), as.integer(co$year), co$first_author), ]
  c(intersect(co$cohort, x), sort(setdiff(x, co$cohort)))
}

# ---- cohorts: one colour each, from Okabe-Ito and Paul Tol's muted set, assigned so that the closest pairs differ in hue
# family; where colour alone identifies a cohort among points it is paired with a shape, five parenchyma cohorts circles and
# the other five triangles (each close pair split between them), blood squares
COHORT_COLOURS <- c(Zhang2025 = "#E69F00", Adams2020 = "#0072B2", Lv2026 = "#009E73", Villasenor2023 = "#CC79A7", Watanabe2022 = "#56B4E9",
                    Kaur2026 = "#D55E00", Li2023 = "#999933", Huang2022 = "#882255", Bui2021 = "#332288", Wang2023 = "#44AA99",
                    Heo2025 = "#666666", Jimenez2026 = "#A6761D", Rustam2023 = "#117733", Liegeois2022 = "#DDCC77")
COHORT_SHAPES <- c(Zhang2025 = 16, Adams2020 = 16, Lv2026 = 16, Villasenor2023 = 16, Watanabe2022 = 16, Kaur2026 = 17, Li2023 = 17,
                   Huang2022 = 17, Bui2021 = 17, Wang2023 = 17, Heo2025 = 15, Jimenez2026 = 15, Rustam2023 = 15, Liegeois2022 = 15)

# ---- labels: "vs" between the two sides of a comparison in every figure and table label; applied at display to curated
# values written with "v" (e.g. the repository outcome "no COPD v control")
vs_label <- function(x) gsub("(?<=\\S) v (?=\\S)", " vs ", x, perl = TRUE)

# ---- flow diagram (fig1_prisma.R): rounded box outline and polyline with rounded corners, both in mm ---------------------
RAD <- 1.2                     # corner radius of the flow boxes (mm)
FLOW_PAD <- 1.4                # padding inside a box (mm)
FLOW_GAPX <- 2.2; FLOW_GAPY <- 5   # gap between columns and between rows of boxes (mm)
FLOW_BAR_W <- 3.4; FLOW_BAR_GAP <- 1.6   # PRISMA phase bars on the left: width and gap to the boxes (mm)
FLOW_LW <- 0.3                 # box outlines, arrows and elbows
FLOW_LINEHEIGHT <- 0.95        # line height of box text
FLOW_ARROW <- arrow(length = grid::unit(1.1, "mm"), type = "closed")
COL_PHASE <- "#EEEEEE"         # fill of the PRISMA phase bars (the same light grey as COL_NOT_TESTABLE)
rrect <- function(x0, x1, y0, y1, r = RAD, k = 8) {                 # rounded rectangle as a polygon
  a <- seq(0, pi / 2, length.out = k)
  cbind(c(x1 - r + r * cos(a), x0 + r - r * sin(a), x0 + r - r * cos(a), x1 - r + r * sin(a)),
        c(y1 - r + r * sin(a), y1 - r + r * cos(a), y0 + r - r * sin(a), y0 + r - r * cos(a)))
}
# tissue-source vocabulary: the words of each source code of pipeline_py/inputs/cohort_contrasts.tsv, and the comparison label
# "cases' source vs controls' source" (an arm mixing sources joins them with "or" when the split per donor is not reported,
# "and" when it is); for blood and BAL the procedure alone here, set in GROUP_WORD by scripts/lib/fig_groups.R
SOURCE_WORD <- c(explant = "explant", lvrs = "LVRS", resection = "resection", organ_donor = "organ donor", bronchoscopy = "bronchoscopy",
                 venipuncture = "venipuncture")
source_words <- function(code) { j <- if (grepl("_and_", code)) " and " else " or "
  w <- strsplit(code, "_(or|and)_")[[1]]; stopifnot(all(w %in% names(SOURCE_WORD))); paste(SOURCE_WORD[w], collapse = j) }
comparison_label <- function(case_code, control_code) {
  cap <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  if (case_code == control_code && case_code %in% c("bronchoscopy", "venipuncture")) return(cap(SOURCE_WORD[[case_code]]))
  paste(cap(source_words(case_code)), "vs", source_words(control_code)) }

# Label orientation: column labels at 45 degrees, row labels horizontal. col_label_text() is the axis text of column labels at
# the bottom; col_label_text_top() for labels above the columns
COL_LABEL_ANGLE <- 45
col_label_text <- function(size = BASE_SIZE - 1, ...) ggplot2::element_text(size = size, angle = COL_LABEL_ANGLE, hjust = 1, vjust = 1, ...)
col_label_text_top <- function(size = BASE_SIZE - 1, ...) ggplot2::element_text(size = size, angle = COL_LABEL_ANGLE, hjust = 0, vjust = 0, ...)


rbar <- function(x0, x1, y0, y1, rx, ry, k = 8) {   # bar with rounded top corners and a flat base, as a polygon;
  a <- seq(0, pi / 2, length.out = k)                # rx, ry: the corner radius in each axis's data units,
  rx <- min(rx, (x1 - x0) / 2); ry <- min(ry, y1 - y0)   # so the corner is round on the page when the axes differ in scale
  cbind(c(x0, x0, x0 + rx - rx * cos(a), x1 - rx + rx * sin(a), x1, x1),
        c(y0, y1 - ry, y1 - ry + ry * sin(a), y1 - ry + ry * cos(a), y1 - ry, y0))
}
rpath <- function(x, y, r = 2, k = 8) {                       # polyline with each interior corner rounded
  ox <- x[1]; oy <- y[1]
  for (i in 2:(length(x) - 1)) {
    ux1 <- sign(x[i - 1] - x[i]); uy1 <- sign(y[i - 1] - y[i]); ux2 <- sign(x[i + 1] - x[i]); uy2 <- sign(y[i + 1] - y[i])
    t <- seq(0, 1, length.out = k); ax <- x[i] + r * ux1; ay <- y[i] + r * uy1; bx <- x[i] + r * ux2; by <- y[i] + r * uy2
    ox <- c(ox, (1 - t)^2 * ax + 2 * (1 - t) * t * x[i] + t^2 * bx); oy <- c(oy, (1 - t)^2 * ay + 2 * (1 - t) * t * y[i] + t^2 * by)
  }
  data.frame(x = c(ox, x[length(x)]), y = c(oy, y[length(y)]))
}
# a text's width in mm at a font size (default the script's FS) and face, measured with the figure font
mmw <- function(s, size = FS, face = "plain") vapply(s, function(z) grid::convertWidth(grid::grobWidth(grid::textGrob(z,
  gp = grid::gpar(fontsize = size, fontfamily = FONT_FAMILY, fontface = face))), "mm", valueOnly = TRUE), 0)

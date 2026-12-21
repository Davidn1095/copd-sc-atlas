################################################################################
# Shared labels of the figures: cohorts as "first author year", tissues, groups of comparisons and comparison labels, the
# cell-type hierarchy and row order, display names and Hallmark set names. Sourced after figure_functions.R and figure_style.R (it uses
# comparison_label() and cohort_order()).
# Inputs: pipeline_py/inputs/review/cohorts.tsv, pipeline_py/inputs/review/screening.tsv, pipeline_py/reference/hlca_hierarchy.tsv
################################################################################
local({
  rd <- function(f, cm = "") read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, comment.char = cm)
  REVIEW <- file.path(PROJECT_ROOT, "pipeline_py", "inputs", "review")
  # cohorts: "first author year", the study that produced the cohort
  CO <- rd(file.path(REVIEW, "cohorts.tsv"), "#"); SCR <- rd(file.path(REVIEW, "screening.tsv"))
  REC <- c(Bui2021 = "PMID:33106805", Kaur2026 = "OTHER:kaur2026")   # screening record of the study
  crec <- ifelse(CO$cohort %in% names(REC), REC[CO$cohort], SCR$record_id[match(CO$pmid, SCR$pmid)]); stopifnot(!anyNA(crec))
  COHORT_LABEL <<- setNames(sub("^(\\S+) ((19|20)\\d\\d).*$", "\\1 \\2", SCR$study_label[match(crec, SCR$record_id)]), CO$cohort)
  HLCA_HIER <<- rd(file.path(PROJECT_ROOT, "pipeline_py", "reference", "hlca_hierarchy.tsv"))
})

# tissues, in the paper's order
TISSUE_WORD <- c(parenchyma = "Parenchyma", distal_airway = "Distal airway", bal = "BAL", blood = "Blood")
# groups of comparisons: labels from comparison_label() of the group's sources
GROUP_ORDER <- c("explant_vs_organ_donor", "resection_vs_resection", "organ_donor_vs_organ_donor", "venipuncture", "bronchoscopy")
GROUP_WORD <- c(explant_vs_organ_donor = comparison_label("explant", "organ_donor"), resection_vs_resection = comparison_label("resection", "resection"),
                organ_donor_vs_organ_donor = comparison_label("organ_donor", "organ_donor"), venipuncture = comparison_label("venipuncture", "venipuncture"),
                bronchoscopy = comparison_label("bronchoscopy", "bronchoscopy"))
# a comparison's label: its cohort's; the group heading above each column tells the comparisons of one cohort apart.
# cmp_label_long() adds the case grade or control groups for a table with no group heading
SUFFIX <- c(Zhang2025_g4_dnaz = ", GOLD 4", Zhang2025_g12_ua = ", GOLD 1-2", Zhang2025_ua_dnaz = ", UA vs DNAZ")
cmp_label <- local({ L <- COHORT_LABEL
  function(cmp) setNames(unname(L[cmp$cohort]), cmp$comparison) })
cmp_label_long <- local({ L <- COHORT_LABEL
  function(cmp) setNames(paste0(L[cmp$cohort], ifelse(cmp$comparison %in% names(SUFFIX), SUFFIX[cmp$comparison], "")),
                         cmp$comparison) })

# cell types: HLCA levels 1 to 3 of a label (at whichever level it is named), the lung lineage order, the blood order
hl <- function(x) { for (c in c("ann_level_1", "ann_level_2", "ann_level_3", "ann_level_4", "ann_level_5", "ann_finest_level")) {
  k <- which(HLCA_HIER[[c]] == x); if (length(k)) return(unlist(HLCA_HIER[k[1], c("ann_level_1", "ann_level_2", "ann_level_3")])) }
  c(ann_level_1 = NA, ann_level_2 = NA, ann_level_3 = NA) }
LUNG_LIN_ORDER <- c("Airway epithelium", "Submucosal Gland", "Alveolar epithelium", "Blood vessels", "Lymphatic EC", "Fibroblast lineage",
                    "Smooth muscle", "Mesothelium", "Other stroma", "Macrophages", "Monocytes", "Dendritic cells", "Mast cells", "Neutrophils",
                    "T cell lineage", "Innate lymphoid cell NK", "B cell lineage")
BL_ORDER <- c("Tcm/Naive helper T cells", "Regulatory T cells", "T cells", "Cycling T cells", "Tcm/Naive cytotoxic T cells",
              "Tem/Trm cytotoxic T cells", "Tem/Temra cytotoxic T cells", "Cytotoxic T cells", "MAIT cells", "gamma-delta T cells",
              "CD16+ NK cells", "CD16- NK cells", "Cycling NK cells", "Naive B cells", "Memory B cells", "Plasma cells", "Classical monocytes",
              "Non-classical monocytes", "DC2", "DC1", "pDC", "Basophils", "HSC/MPP", "Megakaryocytes/platelets", "Platelet complexes")
# lung DE cell types in row order: HLCA level 1, the lineage order of LUNG_LIN_ORDER, level 3, name
lung_order <- function(cts) {
  LL <- t(vapply(cts, hl, character(3))); colnames(LL) <- c("l1", "l2", "l3"); stopifnot(!anyNA(LL)); LL <- data.frame(label = cts, LL)
  LL$lineage <- ifelse(LL$l2 %in% c("Myeloid", "Lymphoid"), ifelse(LL$l3 %in% c("Dendritic cells", "Monocytes", "Macrophages", "Mast cells", "Neutrophils",
                       "T cell lineage", "Innate lymphoid cell NK", "B cell lineage"), LL$l3, NA), LL$l2)
  stopifnot(all(LL$lineage %in% LUNG_LIN_ORDER))
  LL$label[order(match(LL$l1, c("Epithelial", "Endothelial", "Stroma", "Immune")), match(LL$lineage, LUNG_LIN_ORDER), LL$l3, LL$label)] }
display <- function(x) sub("gamma-delta", "γδ", x, fixed = TRUE)

# Hallmark set names in sentence case
pw_label <- function(x) {
  s <- tolower(gsub("_", " ", sub("^HALLMARK_", "", x)))
  acro <- c(ifn = "IFN", il2 = "IL2", il6 = "IL6", uv = "UV", dna = "DNA", myc = "MYC", mtorc1 = "MTORC1", pi3k = "PI3K", akt = "AKT",
            mtor = "MTOR", tnfa = "TNFA", nfkb = "NFKB", tgf = "TGF", e2f = "E2F", g2m = "G2M", p53 = "p53", wnt = "WNT", stat3 = "STAT3",
            stat5 = "STAT5", jak = "JAK", kras = "KRAS", ros = "ROS", v1 = "v1", v2 = "v2", dn = "down")
  for (k in names(acro)) s <- gsub(paste0("\\b", k, "\\b"), acro[[k]], s)
  paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s))) }

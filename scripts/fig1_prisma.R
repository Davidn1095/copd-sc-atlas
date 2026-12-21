#!/usr/bin/env Rscript
################################################################################
# fig1_prisma.R -- Supplementary Figure S1, the PRISMA 2020 flow of the search:
#   - identification: PubMed and Europe PMC per search round, and the data repositories;
#   - after the audited studies: the studies not reanalysed by first failing criterion of the reanalysis tier, the
#     studies with data for reanalysis, and the cohorts reanalysed by tissue, in the database column with their side boxes.
# Output: manuscript/figures/Fig1_prisma.pdf
################################################################################
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())
source(file.path(PROJECT_ROOT, "scripts", "lib", "functions.R"))
source(file.path(PROJECT_ROOT, "scripts", "lib", "figure_style.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUTF <- file.path(PROJECT_ROOT, "manuscript", "figures"); dir.create(OUTF, showWarnings = FALSE, recursive = TRUE)
REP <- file.path(PROJECT_ROOT, "results", "repro"); CUR <- file.path(PROJECT_ROOT, "data", "curated"); SS <- file.path(CUR, "study_search")
FIGS <- "1"
rd <- function(f) read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, check.names = FALSE, na.strings = character(0))

# PRISMA 2020 flow, black and white: database and other-method columns, exclusions to the side with their reasons
# (reason codes of flow.tsv, summed over the first and revised searches), ending in the two sets: the audited studies
# and the reanalysed cohorts, with the PRISMA phases (identification, screening, included) as bars on the left. Units
# are mm; each box is sized to its own wrapped text, with rounded corners.
if ("1" %in% FIGS) {
  F <- rd(file.path(SS, "flow.tsv")); F$step <- trimws(F$step)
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
  AS <- read_analysis_set(); unpub <- toupper(rd(file.path(REP, "references", "refs_manual.tsv"))$key)
  n_pub <- sum(!toupper(AS$dataset) %in% unpub)
  # repository datasets linked to publications outside the literature set: which publications were assessed (the 'other
  # methods' records of screening.tsv, matched by PMID or DOI); datasets whose only link is a consortium paper reach none
  SCR <- rd(file.path(SS, "screening.tsv")); ids <- function(x) { v <- trimws(unlist(strsplit(x, ";"))); v[nzchar(v)] }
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
  NQ <- read.delim(file.path(SS, "repository_dataset_outcomes.tsv"), comment.char = "#", colClasses = "character")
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
  RC1 <- read.delim(file.path(SS, "records.tsv"), colClasses = "character", quote = "", na.strings = character(0))
  RC2 <- read.delim(file.path(SS, "records_v2.tsv"), colClasses = "character", quote = "", na.strings = character(0))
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
  CO <- read.delim(file.path(CUR, "cohorts.tsv"), comment.char = "#", colClasses = "character")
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
  save_nature_fig(p, file.path(OUTF, "Fig1_prisma.pdf"), width = wd / 25.4, height = (8 - min(D$y0)) / 25.4)
}


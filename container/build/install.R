# R packages, with CRAN pinned to the Posit Package Manager snapshot of 2026-10-22 and Bioconductor 3.23. curl stays at the base
# image's version. Once locks/R.tsv exists, every package must end at its locked version: a CRAN package that does not is
# installed at that version from the CRAN archive, anything else that differs stops the build. A build of the locks' own tag
# (locks/tag.txt) stops on any package not in the lock; a build of a new tag (PULMONARY_TAG) may add only the packages
# in `added` and their dependencies.
options(Ncpus = 4L, warn = 1, repos = c(CRAN = "https://p3m.dev/cran/__linux__/noble/2026-10-22"))
stopifnot(as.character(BiocManager::version()) == "3.23")

cran <- c("Seurat", "SeuratObject", "Matrix", "ggplot2", "patchwork", "gtable", "scales", "future", "data.table", "xml2",
          "curl", "reticulate", "hdf5r", "readxl", "jsonlite", "digest", "remotes")
bioc <- c("limma", "edgeR", "speckle", "SingleR", "SingleCellExperiment", "scuttle", "scDblFinder", "BiocParallel",
          "AnnotationDbi", "org.Hs.eg.db",
          "decontX", "scater",   # called through rpy2 by pipeline_py/01_quality_control.py
          "fgsea")               # pipeline_py/07_gene_sets.py (fgseaMultilevel)
added <- c("fgsea")              # packages that a build of a new tag may add
BiocManager::install(c(cran, bioc), ask = FALSE, update = FALSE)
# decontX from source: the Bioconductor binary links libtbb.so.2, which Ubuntu 24.04 does not ship
BiocManager::install("decontX", type = "source", force = TRUE, update = FALSE, ask = FALSE)

for (p in c(cran, bioc)) suppressPackageStartupMessages(library(p, character.only = TRUE))

lockf <- "/opt/pulmonary-locks/R.tsv"
if (file.exists(lockf)) {
  lock <- read.delim(lockf, colClasses = "character")
  have <- function() { ip <- installed.packages(); setNames(ip[, "Version"], ip[, "Package"]) }
  off <- function() { h <- have(); lock[is.na(h[lock$Package]) | h[lock$Package] != lock$Version, ] }
  o <- off()
  fix <- o[o$Repository %in% c("CRAN", "RSPM"), ]
  for (k in seq_len(nrow(fix))) {
    message("installing locked CRAN version ", fix$Package[k], " ", fix$Version[k])
    remotes::install_version(fix$Package[k], version = fix$Version[k], repos = "https://cloud.r-project.org",
                             upgrade = "never", dependencies = FALSE)
  }
  o <- off()
  if (nrow(o)) { h <- have()
    stop("packages not at their locked version: ", paste0(o$Package, " ", o$Version, " (installed ", h[o$Package], ")", collapse = "; ")) }
  extra <- setdiff(names(have()), lock$Package)
  tagf <- "/opt/pulmonary-locks/tag.txt"
  same_tag <- file.exists(tagf) && identical(readLines(tagf, warn = FALSE)[1], Sys.getenv("PULMONARY_TAG"))
  if (!same_tag) {
    deps <- unlist(tools::package_dependencies(added, db = installed.packages(), recursive = TRUE,
                                               which = c("Depends", "Imports", "LinkingTo")))
    extra <- setdiff(extra, c(added, deps))
  }
  if (length(extra)) stop("packages not in the lock: ", paste(extra, collapse = ", "))
  cat("R packages: all", nrow(lock), "locked packages at their locked versions",
      if (!same_tag) paste0("; added for ", Sys.getenv("PULMONARY_TAG"), ": ",
                            paste(sort(setdiff(names(have()), lock$Package)), collapse = ", ")), "\n")
} else cat("R packages: no lock yet; tests/export_locks.sh writes it\n")

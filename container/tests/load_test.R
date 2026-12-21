# Load test of the image's R: R and Bioconductor versions, every package the scripts load at the versions of
# Bioconductor 3.23 and the 2026-10-22 CRAN snapshot, a small speckle (propeller) and limma-voom run, anndata through
# reticulate, pdftotext, decontX with an empty-droplet background, and no host library on the path.
stopifnot(paste(R.version$major, R.version$minor, sep = ".") == "4.6.1", as.character(BiocManager::version()) == "3.23")
want <- c(Seurat = "5.6.0", SeuratObject = "5.4.0", Matrix = "1.7.6", limma = "3.68.5", edgeR = "4.10.7", speckle = "1.12.0",
          SingleR = "2.14.2", SingleCellExperiment = "1.34.0", scuttle = "1.22.0", scDblFinder = "1.26.9",
          BiocParallel = "1.46.0", AnnotationDbi = "1.74.0", org.Hs.eg.db = "3.23.1", ggplot2 = "4.0.3", patchwork = "1.3.2",
          gtable = "0.3.6", scales = "1.4.0", future = "1.80.0", data.table = "1.18.6.1", xml2 = "1.6.0", reticulate = "1.47.0",
          hdf5r = "1.3.16", readxl = "1.6.0", jsonlite = "2.0.0", digest = "0.6.39", decontX = "1.10.0", scater = "1.40.2",
          fgsea = "1.38.0")   # pipeline_py/07_gene_sets.py
got <- vapply(names(want), function(p) as.character(packageVersion(p)), "")
bad <- got != want
if (any(bad)) stop("versions: ", paste0(names(want)[bad], " ", got[bad], " (expected ", want[bad], ")", collapse = "; "))
for (p in c(names(want), "curl")) suppressPackageStartupMessages(library(p, character.only = TRUE))
if (any(grepl("^/(home|mnt)", .libPaths()))) stop("a host library is on the path: ", paste(.libPaths(), collapse = " "))

# composition (propeller) and donor-level differential expression on simulated counts
set.seed(1)
cl <- sample(c("A", "B", "C"), 600, replace = TRUE); smp <- rep(paste0("s", 1:6), each = 100); grp <- rep(c("x", "y"), each = 300)
pr <- speckle::propeller(clusters = cl, sample = smp, group = grp)
stopifnot(nrow(pr) == 3, all(pr$P.Value >= 0 & pr$P.Value <= 1))
y <- edgeR::DGEList(matrix(rpois(600, 20), 100, 6)); y <- edgeR::calcNormFactors(y)
fit <- limma::eBayes(limma::lmFit(limma::voomWithQualityWeights(y, model.matrix(~ grp[c(1, 101, 201, 301, 401, 501)])),
                                  model.matrix(~ grp[c(1, 101, 201, 301, 401, 501)])))
stopifnot(nrow(limma::topTable(fit, coef = 2, number = Inf)) == 100)
stopifnot(nrow(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, "TP53", "ENTREZID", "SYMBOL")) == 1)

# ambient RNA (decontX, as pipeline_py/01_quality_control.py: clusters z, background droplets, seed 12345)
cnt <- matrix(rpois(200 * 300, 1), 200, 300, dimnames = list(paste0("g", 1:200), paste0("c", 1:300)))
bg <- matrix(rpois(200 * 500, 0.05), 200, 500, dimnames = list(paste0("g", 1:200), paste0("e", 1:500)))
dx <- decontX::decontX(SingleCellExperiment::SingleCellExperiment(list(counts = cnt)), z = rep(1:3, 100),
                       background = SingleCellExperiment::SingleCellExperiment(list(counts = bg)), seed = 12345, verbose = FALSE)
stopifnot(all(dim(decontX::decontXcounts(dx)) == dim(cnt)), all(dx$decontX_contamination >= 0 & dx$decontX_contamination <= 1))

# anndata through reticulate, on the image's Python
stopifnot(Sys.getenv("RETICULATE_PYTHON") == "/opt/venv/bin/python")
ad <- reticulate::import("anndata")
stopifnot(reticulate::py_config()$python == "/opt/venv/bin/python", as.character(ad$`__version__`) == "0.13.4")

# gene sets (fgsea, as pipeline_py/07_gene_sets.py: fgseaMultilevel, minSize 5, seed 42, serial)
set.seed(7); st <- setNames(rnorm(500), paste0("g", 1:500)); st[1:25] <- st[1:25] + 2
set.seed(42); fg <- fgsea::fgseaMultilevel(list(top = paste0("g", 1:25), rnd = paste0("g", 301:340)), st, minSize = 5, BPPARAM = BiocParallel::SerialParam())
stopifnot(nrow(fg) == 2, fg$padj[fg$pathway == "top"] < 0.05, fg$NES[fg$pathway == "top"] > 0)

# pdftotext (poppler-utils)
stopifnot(nzchar(Sys.which("pdftotext")))
cat("load test passed:", paste(names(got), got, collapse = ", "), "\n")

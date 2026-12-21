################################################################################
# figure_functions.R -- the project root, logging and the reader of the analysis set; 11_figures.R sources it first.
################################################################################
if (!interactive()) pdf(NULL)   # no Rplots.pdf from a stray implicit print

# PROJECT_ROOT is the single workspace root; the script runs from it
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", getwd())

log_msg <- function(...) {
  msg <- paste0(...)
  cat(format(Sys.time(), "[%H:%M:%S] "), msg, "\n", sep = "")
}

# pipeline_py/inputs/analysis_set.tsv: one row per cohort of the analysis (its header defines the columns)
read_analysis_set <- function(path = file.path(PROJECT_ROOT, "pipeline_py", "inputs", "analysis_set.tsv")) {
  utils::read.delim(path, comment.char = "#", stringsAsFactors = FALSE, quote = "")
}

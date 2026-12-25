# Open Helminth-Nanopore.Rproj in RStudio and click Source on this file.
source("R/report.R")

hnap_python <- function(python = Sys.getenv("HNAP_PYTHON", "")) {
  if (!nzchar(python)) {
    candidates <- c(Sys.which("python3"), "/usr/local/bin/python3",
                    "/opt/homebrew/bin/python3", Sys.which("python"))
    python <- candidates[file.exists(candidates)][1]
  }
  if (is.na(python) || !file.exists(python))
    stop("Set HNAP_PYTHON to the full path to Python 3.9 or later.")
  python
}

verify_run <- function(out, input = NULL, demo = FALSE, python = Sys.getenv("HNAP_PYTHON", "")) {
  if (demo && !is.null(input)) stop("Choose either demo or input.")
  mode <- if (demo) "--demo" else if (!is.null(input))
    c("--input", shQuote(normalizePath(input, mustWork=TRUE))) else character()
  status <- system2(hnap_python(python),c("verify.py","check",
                    shQuote(normalizePath(out,mustWork=TRUE)),mode))
  if (status != 0L) stop("Run verification failed. See output above.")
  invisible(TRUE)
}

run_qc <- function(input = NULL, out = NULL, python = Sys.getenv("HNAP_PYTHON", "")) {
  python <- hnap_python(python)
  demo <- is.null(input)
  if (is.null(out)) {
    prefix <- if (demo) "demo-" else "run-"
    out <- file.path("results", paste0(prefix, format(Sys.time(), "%Y%m%d-%H%M%S")))
  }
  out <- path.expand(out)
  if (file.exists(out)) stop("Choose a new output directory. Existing output is protected.")
  mode <- if (demo) "--demo" else c("--input", shQuote(normalizePath(input, mustWork = TRUE)))
  status <- system2(python, c("qc.py", "--expect-report", mode, "--out", shQuote(out)))
  if (status != 0L) stop("FASTQ processing failed. See the Python message above.")
  rows <- read.csv(file.path(out, "summary.csv"), stringsAsFactors = FALSE)
  profiles <- read.csv(file.path(out, "profiles.csv"), stringsAsFactors = FALSE)
  render_report(rows, file.path(out, "report.pdf"), demo, profiles = profiles)
  status <- system2(python,c("verify.py","finish-report",shQuote(out),as.character(getRversion())))
  if (status != 0L) stop("PDF was produced but the run record is incomplete.")
  message("Saved QC tables, PDF and run-manifest.json in ", normalizePath(out))
  invisible(rows)
}

if (interactive()) {
  message("Demo: run_qc()   |   Own data: run_qc('/path/to/run')")
} else if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript run.R [--demo | input] [new-output-directory]")
  run_qc(if (length(args) && args[1] != "--demo") args[1] else NULL,
         if (length(args) == 2L) args[2] else NULL)
}

# Open the HNAP project in RStudio, then click Source on this file.
if (!all(file.exists(c("run.R", "qc.py", "verify.py", "R/report.R",
                         "Workspace.R", "Workspace.html", "workspace.py"))))
  stop("Open Helminth-Nanopore.Rproj first, then source Start.R.")
source("Workspace.R", local=TRUE)

# Picking a chunk is a portable way to select a run in the base R file dialog.
hnap_run_folder <- function(path) {
  here <- dirname(normalizePath(path, mustWork=TRUE))
  if (dir.exists(path) || !grepl("\\.(fastq|fq)(\\.gz)?$", path, ignore.case=TRUE))
    stop("Select a FASTQ file inside a barcode folder.")
  while (here != dirname(here)) {
    if (grepl("^((barcode|nb)0*[1-9][0-9]{0,2}|unclassified)$",
              basename(here), ignore.case=TRUE))
      return(dirname(here))
    here <- dirname(here)
  }
  stop("No barcode folder found. Choose the single FASTQ option or enter the run folder.")
}

hnap_preview <- function(input, python=hnap_python()) {
  spec <- system2(python, c("qc.py", "--preview", "--input", shQuote(input)), stdout=TRUE)
  if (!is.null(attr(spec, "status")) || length(spec) != 1L)
    stop("Could not list FASTQ files. Check the selected folder and Python messages.")
  fields <- strsplit(spec, ",", fixed=TRUE)[[1]]
  if (!length(fields) || !all(grepl("^(BC[0-9]{2,3}|Single|Unclassified)=[1-9][0-9]*$", fields)))
    stop("Unexpected file list. Check the HNAP installation.")
  counts <- as.numeric(sub(".*=", "", fields))
  cat("Selected   ", input, "\n", sep="")
  cat(sprintf("Found       %d FASTQ file(s) across %d group(s)\n", sum(counts), length(counts)))
  cat(strwrap(paste(gsub("=", " x ", fields, fixed=TRUE), collapse=", "),
              width=72, indent=2, exdent=2), sep="\n")
  spec
}

hnap_guide <- function(choose=utils::menu, pick=file.choose, ask=readline,
                       results="results", open=utils::browseURL, view=utils::View) {
  cancel <- function() {
    message("Cancelled. No new results written.")
    invisible(NULL)
  }
  select_file <- function(hint) {
    message(hint)
    path <- tryCatch(pick(), error=function(e) {
      if (grepl("cancel", conditionMessage(e), ignore.case=TRUE)) return("")
      stop(e)
    })
    if (!length(path) || is.na(path[1]) || !nzchar(path[1])) return("")
    if (length(path) != 1L) stop("Choose one file.")
    path
  }
  text_path <- function(prompt) {
    s <- trimws(ask(prompt))
    if (grepl("^'.*'$|^\".*\"$", s)) s <- substr(s, 2L, nchar(s)-1L)
    path.expand(s)
  }

  cat("\nHNAP  1.0   |   Local FASTQ quality control\n")
  task <- choose(c("Whole run  -  pick one FASTQ inside a barcode folder",
                   "Whole run  -  enter the folder containing barcode folders",
                   "Single FASTQ file only",
                   "Try the synthetic demo",
                   "Check saved results using run-manifest.json",
                   "Open saved results in a new workspace"),
                 title="Choose a task. Enter 0 to cancel.")
  if (!task) return(cancel())
  python <- hnap_python()
  if (task %in% c(5L, 6L)) {
    file <- select_file("Choose run-manifest.json from the saved results folder.")
    if (!nzchar(file)) return(cancel())
    if (basename(file) != "run-manifest.json" || dir.exists(file))
      stop("Choose the file named run-manifest.json.")
    out <- dirname(normalizePath(file, mustWork=TRUE))
    verify_run(out, python=python)
    message("Saved files match the record. For a full replay use verify_run() with the original software.")
    if (task == 6L) {
      dir.create(results, recursive=TRUE, showWarnings=FALSE)
      workspace <- open_workspace(c("Saved run"=out), out=tempfile("workspace-", tmpdir=results,
                                   fileext=".html"), open=FALSE, python=python)
      open(workspace)
      return(invisible(list(folder=out, verification="integrity", workspace=workspace)))
    }
    return(invisible(list(folder=out, verification="integrity")))
  }

  demo <- task == 4L
  input <- spec <- NULL
  if (demo) {
    cat("Demo        1,000 synthetic reads in four groups\n")
  } else {
    if (task == 2L) {
      input <- text_path("Run folder (blank cancels) > ")
      if (!nzchar(input)) return(cancel())
      if (!dir.exists(input)) stop("Enter a folder containing barcode01, barcode02, etc.")
    } else {
      input <- select_file(if (task == 1L) "Select one FASTQ inside a barcode folder to include the entire run."
                           else "Select one FASTQ. Other files will be excluded.")
      if (!nzchar(input)) return(cancel())
      if (dir.exists(input)) stop("Choose a FASTQ file.")
      if (task == 1L) input <- hnap_run_folder(input)
    }
    input <- normalizePath(input, mustWork=TRUE)
    spec <- hnap_preview(input, python)
  }

  stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
  default <- file.path(results, paste0(if (demo) "demo-" else "run-", stamp))
  cat("Save to     ", default, "\n", sep="")
  out <- text_path("Press Return to accept or enter a new output folder > ")
  if (!nzchar(out)) out <- default
  if (file.exists(out)) stop("Output already exists. Choose a new folder to protect previous results.")
  cat("Output      ", out, "\n", sep="")
  check <- choose(c("Run and replay all inputs to verify both tables",
                    "Run once and check saved file integrity only"),
                  title="Start now? Full replay reads all inputs twice. Enter 0 to cancel.")
  if (!check) return(cancel())

  message("[1/3] Running QC")
  rows <- run_qc(input, out, python, progress=TRUE, expected_groups=spec)
  out <- normalizePath(out, mustWork=TRUE)
  message("[2/3] Checking results")
  if (check == 1L) {
    verify_run(out, input=input, demo=demo, python=python, progress=TRUE)
    verified <- "replay"
  } else {
    verify_run(out, python=python)
    verified <- "integrity"
  }

  message("[3/3] Building the offline workspace")
  label <- if (demo) "Synthetic demo" else "QC run"
  workspace <- open_workspace(setNames(out, label), out=file.path(out, "workspace.html"),
                              open=FALSE, python=python)
  total <- rows[rows$barcode == "Total", ]
  fmt <- function(x) format(x, big.mark=",", scientific=FALSE, trim=TRUE)
  cat(sprintf("\nComplete   |   %s verified\n", verified))
  cat(sprintf("%s reads  |  %s bases  |  median %s bp  |  Q20+ %.2f%% of bases\n",
              fmt(total$reads), fmt(total$bases), fmt(total$median_bp), total$q20_base_pct))
  cat("Folder     ", out, "\n", sep="")
  dashboard <- NULL
  actions <- c("Open PDF report", "View the summary table")
  if (requireNamespace("jsonlite", quietly=TRUE))
    actions <- c(actions, "Create and open an offline dashboard")
  actions <- c(actions, "Open the verified run in the workspace")
  repeat {
    action <- choose(actions, title="Review results. Enter 0 to finish.")
    if (!action) break
    if (action == length(actions)) {
      open(workspace)
      next
    }
    if (action == 1L) open(file.path(out, "report.pdf"))
    if (action == 2L) view(rows)
    if (action == 3L) {
      if (is.null(dashboard)) {
        source("dashboard.R", local=TRUE)
        dashboard <- build_dashboard(out, demo=demo, open=FALSE)
        actions[3] <- "Reopen dashboard"
      }
      open(dashboard)
    }
  }
  invisible(list(folder=out, summary=rows, verification=verified, dashboard=dashboard,
                 workspace=workspace))
}

if (interactive()) hnap_guide()

# Script the console decisions without opening native windows.
source("Start.R")
local({
  root <- tempfile("HNAP test ")
  dir.create(root)
  on.exit(unlink(root, recursive=TRUE))
  input <- file.path(root, "test run's files")
  a <- file.path(input, "NB01", "chunk", "one.fastq")
  b <- file.path(input, "unclassified", "two.fq")
  for (p in c(a,b)) {
    dir.create(dirname(p), recursive=TRUE)
    writeLines(c("@test", "ACGT", "+", "IIII"), p)
  }
  fails <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
  responses <- function(values) {
    force(values)
    function(...) {
      if (!length(values)) stop("Unexpected prompt")
      response <- values[[1]]
      values <<- values[-1]
      response
    }
  }
  opened <- character()
  viewed <- NULL
  play <- function(menu, paths=character(), chosen=NULL) {
    hnap_guide(choose=responses(menu), pick=responses(chosen), ask=responses(paths),
               results=file.path(root,"default"),
               open=function(path) {
                 stopifnot(file.exists(path))
                 opened <<- c(opened, path)
               },
               view=function(data) viewed <<- data)
  }

  stopifnot(identical(hnap_run_folder(a), normalizePath(input)),
            identical(hnap_run_folder(b), normalizePath(input)),
            identical(hnap_preview(input), "BC01=1,Unclassified=1"),
            is.null(play(0)), is.null(play(1, chosen="")), is.null(play(1, chosen=NA_character_)),
            is.null(hnap_guide(choose=responses(3),pick=function() NULL)), is.null(play(2, "")),
            is.null(hnap_guide(choose=responses(3),pick=function() stop("file choice cancelled"))),
            fails(play(1, chosen=input)), fails(play(2, a)), fails(play(5, chosen=a)))
  abort <- file.path(root, "cancelled")
  stopifnot(is.null(play(c(1,0), abort, a)), !file.exists(abort))
  stopifnot(fails(play(4, input)), file.exists(a), file.exists(b))

  whole <- play(c(1,1,1,2,3,3,4,0), file.path(root, "whole run"), a)
  stopifnot(whole$verification == "replay", identical(whole$summary,viewed),
            identical(whole$summary$barcode,c("BC01","Unclassified","Total")),
            identical(basename(opened),c("report.pdf","dashboard.html","dashboard.html","workspace.html")),
            all(file.exists(opened)), whole$summary$reads[3]==2)
  single <- play(c(3,2,0), file.path(root, "single run"), a)
  stopifnot(single$verification=="integrity",single$summary$reads[2]==1,
            single$summary$barcode[1]=="Single")
  entered <- play(c(2,1,0), c(paste0('"',input,'"'),file.path(root,"typed")))
  stopifnot(identical(entered$summary,whole$summary))
  demo <- play(c(4,1,0), "")
  stopifnot(demo$summary$reads[5]==1000, startsWith(basename(demo$folder), "demo-"))
  for (result in list(whole, single, entered, demo)) {
    stopifnot(file.exists(result$workspace),
              identical(dirname(result$workspace), result$folder))
    lines <- readLines(result$workspace, warn=FALSE)
    payload <- grep('^<script id="seed"',lines,value=TRUE)
    data <- jsonlite::fromJSON(sub('</script>$','',sub('^[^>]*>','',payload)),simplifyVector=FALSE)
    run <- data[[1]]$runs[[1]]
    stopifnot(identical(run$mode, if(identical(result$folder,demo$folder)) "demo" else "fastq"),
              identical(run$version,"1.0.0"),
              identical(run$tables[["summary.csv"]],paste0(paste(readLines(file.path(result$folder,"summary.csv")),collapse="\n"),"\n")))
  }
  saved <- file.path(whole$folder,"run-manifest.json")
  stopifnot(play(5, chosen=saved)$verification=="integrity")
  before <- list.files(whole$folder)
  reopened <- play(6, chosen=saved)
  stopifnot(identical(before,list.files(whole$folder)),file.exists(reopened$workspace),
            reopened$workspace!=whole$workspace, identical(tail(opened,1),reopened$workspace))
  # A saved result with an altered table must never show the review menu.
  writeLines("changed", file.path(whole$folder, "profiles.csv"))
  stopifnot(fails(play(5, chosen=saved)), fails(play(6, chosen=saved)), length(opened)==5)

  changed <- file.path(root,"changed")
  spec <- hnap_preview(input)
  file.copy(a, file.path(dirname(a), "new.fq"))
  stopifnot(fails(run_qc(input, changed, expected_groups=spec)), !file.exists(changed))
  message("Guided runs, selections, cancellation, review, integrity and preview changes passed.")
})

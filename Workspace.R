# Source from the HNAP project. No file picker or Shiny required.
suppressMessages(source("run.R", local=TRUE))

open_workspace <- function(runs=NULL, project="My project", out=NULL, open=interactive(),
                           python=Sys.getenv("HNAP_PYTHON", "")) {
  if (is.null(runs) && is.null(out)) {
    path <- normalizePath("Workspace.html", mustWork=TRUE)
  } else {
    if (length(runs) && (!is.character(runs) || is.null(names(runs)) ||
        anyNA(runs) || anyNA(names(runs)) || any(!nzchar(names(runs)))))
      stop("Supply a named vector of run folders.")
    if (is.null(out)) {
      dir.create("results", showWarnings=FALSE)
      out <- tempfile("workspace-", tmpdir="results", fileext=".html")
    }
    out <- path.expand(out)
    args <- c("workspace.py", "--project", shQuote(project), "--out", shQuote(out))
    for (i in seq_along(runs))
      args <- c(args, "--run", shQuote(names(runs)[i]),
                shQuote(normalizePath(runs[i], mustWork=TRUE)))
    status <- system2(hnap_python(python), args)
    if (status != 0L) stop("Could not create workspace. Check the Python message above.")
    path <- normalizePath(out, mustWork=TRUE)
  }
  if (open) utils::browseURL(path)
  invisible(path)
}

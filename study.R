# HNAP 0.5 | Local registry of aggregate QC results. Run from the project root.
source("dashboard.R",local=TRUE)

study_data <- function(manifest) {
  if (!file.exists(manifest)) stop("Choose a CSV run register.")
  reg <- read.csv(manifest, colClasses="character", na.strings=NULL,
                  check.names=FALSE, strip.white=TRUE)
  needed <- c("run_id","title","folder","kind")
  if (!nrow(reg) || anyDuplicated(names(reg)) || !all(needed %in% names(reg)))
    stop("Each register needs run_id, title, folder and kind columns.")
  if (!"expected" %in% names(reg)) reg$expected <- ""
  reg[] <- lapply(reg,trimws)
  if (anyNA(reg[needed]) || any(!nzchar(unlist(reg[needed]))) ||
      any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]{0,47}$",reg$run_id)) ||
      anyDuplicated(tolower(reg$run_id))) stop("Use a unique run ID and nonempty fields.")
  if (any(nchar(reg$title)>100) || any(grepl("[[:cntrl:]]",reg$title)))
    stop("Use single-line titles of 100 characters or fewer.")
  if (!all(reg$kind %in% c("real","demo")) || length(unique(reg$kind))!=1)
    stop("Keep real and demo results in separate registers.")
  parent <- dirname(normalizePath(manifest,mustWork=TRUE))
  resolve <- function(path) {
    path <- path.expand(path)
    if (!grepl("^(/|[A-Za-z]:[/\\\\])",path)) path <- file.path(parent,path)
    normalizePath(path,mustWork=TRUE)
  }
  paths <- vapply(reg$folder,resolve,"",USE.NAMES=FALSE)
  if (anyDuplicated(paths)) stop("The same QC folder is listed more than once.")
  signatures <- character(nrow(reg))
  runs <- vector("list",nrow(reg))
  for (i in seq_len(nrow(reg))) {
    x <- reg[i,]
    ref <- if (nzchar(x$expected)) resolve(x$expected) else NULL
    a <- dashboard_data(file.path(paths[i],"summary.csv"),file.path(paths[i],"profiles.csv"),
                        ref,x$title,x$kind=="demo")
    # Independent of row order, label, path and comparison source.
    ids <- sort(a$rows$barcode)
    canonical <- a$rows[match(ids,a$rows$barcode),,drop=FALSE]
    rownames(canonical) <- NULL
    signatures[i] <- as.character(jsonlite::toJSON(
      list(canonical,a$lens[ids],a$quality[ids]),digits=NA))
    prev <- match(signatures[i],signatures[seq_len(i-1)])
    if (!is.na(prev))
      stop("Identical aggregate results for ",reg$run_id[prev]," and ",x$run_id,
           ". Check the source runs before comparing.")
    a$id <- x$run_id
    runs[[i]] <- a
  }
  list(runs=runs)
}

build_study <- function(manifest, output=file.path(dirname(manifest),"study.html"),
                        open=interactive()) {
  if (file.exists(output)) stop("Choose a fresh output file.")
  html <- render_dashboard(study_data(manifest))
  writeLines(enc2utf8(html),output,useBytes=TRUE)
  path <- normalizePath(output,mustWork=TRUE)
  if (open) utils::browseURL(path)
  invisible(path)
}

# Reproducible artificial runs for demonstrating the interface, not real data.
demo_study <- function(folder="results/study-demo",open=interactive()) {
  if (file.exists(folder)) stop("Choose a new demo folder.")
  source("run.R",local=TRUE)
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp,recursive=TRUE))
  dir.create(folder,recursive=TRUE)
  reg <- data.frame(run_id=c("Demo-A","Demo-B","Demo-C"),
                    title=c("First run","Second run","Third run"),
                    folder=c("a","b","c"),kind="demo")
  for (i in 1:3) {
    input <- file.path(tmp,reg$folder[i])
    for (j in 1:5) {
      label <- c("barcode01","barcode02","barcode03","barcode04","unclassified")[j]
      target <- file.path(input,label)
      dir.create(target,recursive=TRUE)
      n <- list(c(160,90,50,20,12),c(118,126,104,80,9),c(92,49,75,64,23))[[i]][j]
      f <- file.path(target,"example.fq")
      records <- vapply(seq_len(n), function(k) {
        len <- 100+((37*k+241*j)%%(700+450*i))
        low <- floor(len*(.015*j+.02*(i-1)))
        paste0("@demo-",i,"-",j,"-",k,"\n",strrep("A",len),"\n+\n",
               strrep("+",low),strrep("I",len-low))
      },"")
      writeLines(records,f)
    }
    run_qc(input,file.path(folder,reg$folder[i]))
  }
  register <- file.path(folder,"runs.csv")
  write.csv(reg,register,row.names=FALSE)
  build_study(register,open=open)
}

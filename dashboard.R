# Local, portable QC dashboard. Run from the HNAP project root.
source("compare.R", local=TRUE)

dashboard_data <- function(summary_csv, profiles_csv, expected_csv=NULL,
                           title="Sequencing run", demo=FALSE) {
  if (!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite first.")
  read_qc <- function(file,fields) {
    a <- read.csv(file, stringsAsFactors=FALSE, check.names=FALSE)
    if (anyDuplicated(names(a)) || !all(fields %in% names(a)))
      stop("Missing or duplicate columns. Choose HNAP summary.csv and profiles.csv.")
    a[,fields,drop=FALSE]
  }
  s <- read_qc(summary_csv,c("barcode","reads","bases","median_bp","n50_bp",
                           "reads_lt_1kb","q20_bases","q30_bases"))
  p <- read_qc(profiles_csv,c("barcode","metric","lower","upper","count"))
  valid <- function(x) is.numeric(x) && all(is.finite(x) & x >= 0 & x <= 2^53-1)
  whole <- function(x) valid(x) && all(x==floor(x))
  if (anyDuplicated(s$barcode) || anyNA(s$barcode) || nrow(s)<2 ||
      !all(grepl("^(BC[0-9]{2,3}|Single|Unclassified|Total)$",s$barcode)) ||
      !("Total" %in% s$barcode) || !setequal(p$barcode,s$barcode) ||
      !all(vapply(s[setdiff(names(s),c("barcode","median_bp"))],whole,logical(1))) ||
      !valid(s$median_bp) || !whole(p$count) || !whole(p$lower) ||
      !whole(p$upper[!is.na(p$upper)]) || anyNA(p$metric) ||
      any(s$reads<1 | s$bases<s$reads | s$median_bp<=0 | s$n50_bp<1) ||
      nrow(p)!=14*nrow(s)) stop("Invalid or mismatched QC inputs.")
  data <- s[s$barcode!="Total",]
  for (key in c("reads","bases","reads_lt_1kb","q20_bases","q30_bases")) {
    if (sum(data[[key]])!=s[[key]][s$barcode=="Total"]) stop("Summary total mismatch.")
  }
  bins <- function(id,metric,lo,hi) {
    a <- p[p$barcode==id & p$metric==metric,]
    a <- a[order(a$lower),]
    if (!identical(as.numeric(a$lower),as.numeric(lo)) ||
        !identical(as.numeric(a$upper),as.numeric(hi))) stop("Unexpected profile bands.")
    a$count
  }
  lengths <- list()
  quality <- list()
  for (i in seq_len(nrow(s))) {
    row <- s[i,]; id <- row$barcode
    l <- bins(id,"length_bp",c(1,seq(500,4000,500),5000),c(seq(499,3999,500),4999,NA))
    q <- bins(id,"base_phred",c(0,10,20,30),c(9,19,29,93))
    if (sum(l)!=row$reads || sum(l[1:2])!=row$reads_lt_1kb || sum(q)!=row$bases ||
        sum(q[3:4])!=row$q20_bases || q[4]!=row$q30_bases)
      stop("Profile counts disagree with summary for ",id)
    lengths[[id]] <- l
    quality[[id]] <- q
  }
  for (v in list(lengths,quality))
    if (any(Reduce("+",v[data$barcode])!=v$Total)) stop("Profile total mismatch.")
  checks <- NULL
  if (!is.null(expected_csv)) {
    scratch <- tempfile()
    on.exit(unlink(scratch,recursive=TRUE), add=TRUE)
    checks <- compare_qc(summary_csv,expected_csv,scratch)
    checks$barcode <- as.character(checks$barcode)
  }
  stopifnot(is.character(title),length(title)==1,!is.na(title),nchar(title)<=100)
  list(title=title,demo=isTRUE(demo),rows=data,
       lens=lengths,quality=quality,checks=checks)
}

dashboard_html <- function(summary_csv, profiles_csv, expected_csv=NULL,
                           title="Sequencing run", demo=FALSE) {
  render_dashboard(dashboard_data(summary_csv,profiles_csv,expected_csv,title,demo))
}

render_dashboard <- function(dataset) {
  payload <- jsonlite::toJSON(dataset,auto_unbox=TRUE,
             na="null",null="null",digits=NA)
  template <- paste(readLines("dashboard-template.html",encoding="UTF-8",warn=FALSE),collapse="\n")
  # Base64 makes title and other data inert inside the document.
  pieces <- strsplit(template,"__HNAP_PAYLOAD__",fixed=TRUE)[[1]]
  stopifnot(length(pieces)==2)
  paste0(pieces[1],jsonlite::base64_enc(charToRaw(enc2utf8(payload))),pieces[2])
}

build_dashboard <- function(folder, expected_csv=NULL, title="Sequencing run",
                            output=file.path(folder,"dashboard.html"), demo=FALSE,
                            open=interactive()) {
  if (file.exists(output)) stop("Choose a fresh output file.")
  html <- dashboard_html(file.path(folder,"summary.csv"), file.path(folder,"profiles.csv"),
                         expected_csv,title,demo)
  writeLines(enc2utf8(html), output, useBytes=TRUE)
  path <- normalizePath(output,mustWork=TRUE)
  if (open) utils::browseURL(path)
  invisible(path)
}

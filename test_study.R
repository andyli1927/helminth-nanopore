# Rscript --vanilla test_study.R
source("study.R")
local({
  d <- tempfile()
  on.exit(unlink(d,recursive=TRUE))
  path <- demo_study(d,open=FALSE)
  reg <- file.path(d,"runs.csv")
  items <- read.csv(reg,stringsAsFactors=FALSE)
  res <- study_data(reg)
  stopifnot(length(res$runs)==3L, all(vapply(res$runs,function(x)x$demo,logical(1))),
            all(vapply(res$runs,function(x)sum(x$rows$reads),numeric(1))==c(332,437,303)))
  html <- paste(readLines(path,encoding="UTF-8"),collapse="\n")
  b64 <- strsplit(strsplit(html,'id="payload" type="text/plain">',fixed=TRUE)[[1]][2],
                  "</script>",fixed=TRUE)[[1]][1]
  json <- rawToChar(jsonlite::base64_dec(b64))
  stopifnot(!grepl(d,json,fixed=TRUE),!grepl("folder",json,fixed=TRUE),
            length(jsonlite::fromJSON(json,simplifyVector=FALSE)$runs)==3)
  check <- function(rows) {
    write.csv(rows,reg,row.names=FALSE)
    study_data(reg)
  }
  fails <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
  stopifnot(fails(build_study(reg,output=path,open=FALSE)))
  change <- items; change$kind[1] <- "real"
  stopifnot(fails(check(change)))
  change <- items; change$run_id[2] <- "demo-a"
  stopifnot(fails(check(change)))
  change <- items; change$folder[2] <- "./a"
  stopifnot(fails(check(change)))
  change <- items; change$run_id[1] <- "=1+1"
  stopifnot(fails(check(change)))
  change <- items; change$folder[2] <- "other"
  dir.create(file.path(d,"other"))
  for(file in c("summary.csv","profiles.csv")) {
    t <- read.csv(file.path(d,"a",file))
    write.csv(t[nrow(t):1,],file.path(d,"other",file),row.names=FALSE,na="")
  }
  stopifnot(fails(check(change)))
  change <- items[1,,drop=FALSE]
  change$folder <- file.path(d,"a")
  change$title <- "Study <1> & check"
  change$expected <- "figures.csv"
  write.csv(data.frame(barcode="NB01",reads=160,mean_bp=NA,median_bp=NA,share_pct=NA),
            file.path(d,change$expected),row.names=FALSE)
  single <- check(change)
  stopifnot(length(single$runs)==1L, single$runs[[1]]$checks$status[1]=="Match")
  message("Register, path handling, duplicate checks, demo separation and reference checks passed.")
})

# Run from the project root with Rscript --vanilla test_dashboard.R.
source("dashboard.R")
source("run.R")
local({
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root,recursive=TRUE))
  demo <- file.path(root,"run")
  a <- run_qc(out=demo)
  expected <- file.path(root,"demo.csv")
  write.csv(data.frame(barcode=c("NB01","NB02","NB03","NB04"),
    reads=c(420,180,316,84),share_pct=c(42,18,31.6,8.4),
    mean_bp=c(1693,1152,2214,587),median_bp=c(1691.5,1142,NA,NA)),
    expected,row.names=FALSE)
  path <- build_dashboard(demo,expected,"<test> & /",demo=TRUE,open=FALSE)
  html <- paste(readLines(path,encoding="UTF-8"),collapse="\n")
  stopifnot(!grepl("<test>",html,fixed=TRUE),!grepl("__HNAP_PAYLOAD__",html,fixed=TRUE))
  payload <- strsplit(strsplit(html,'id="payload" type="text/plain">',fixed=TRUE)[[1]][2],
                      "</script>",fixed=TRUE)[[1]][1]
  data <- jsonlite::fromJSON(rawToChar(jsonlite::base64_dec(payload)))
  stopifnot(data$title=="<test> & /", data$demo, sum(data$rows$reads)==1000,
            sum(data$checks$status=="Match")==14, sum(data$checks$status=="New")==2,
            sum(data$lens$Total)==1000,sum(data$quality$Total)==sum(data$rows$bases))
  fails <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
  stopifnot(fails(build_dashboard(demo,open=FALSE)))
  summary <- file.path(demo,"summary.csv")
  profiles <- file.path(demo,"profiles.csv")
  stopifnot(is.character(dashboard_html(summary,profiles)))
  df <- read.csv(profiles)
  broken <- file.path(root,"broken.csv")
  expect_error <- function(x) {
    write.csv(x,broken,row.names=FALSE)
    stopifnot(fails(dashboard_html(summary,broken)))
  }
  expect_error(df[-1,])
  expect_error(rbind(df,df[1,]))
  df$count[1] <- df$count[1]+1
  expect_error(df)
  a$barcode[1] <- "<invalid>"
  write.csv(a,broken,row.names=FALSE)
  stopifnot(fails(dashboard_html(broken,profiles)))
  invisible(parse("app.R"))
  message("Dashboard data, embedded comparison, invalid inputs and output protection passed.")
})

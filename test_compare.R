# Run with Rscript --vanilla test_compare.R in the project root.
source("compare.R")
local({
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d,recursive=TRUE))
  template <- data.frame(barcode=c("NB01","NB02"), reads=c(2,1),
                         share_pct=c(66.67,33.33),mean_bp=c(4,5),median_bp=c(3.5,NA))
  observed <- data.frame(barcode=c("BC02","BC01","Unclassified","Total"),
                         reads=c(1,2,7,10),bases=c(5,7,28,40),median_bp=c(5,3.5,4,4))
  test <- function(expected=template, obs=observed) {
    x <- file.path(d,"obs.csv"); y <- file.path(d,"expected.csv")
    write.csv(obs,x,row.names=FALSE)
    write.csv(expected,y,row.names=FALSE,na="NR")
    out <- tempfile(tmpdir=d)
    result <- compare_qc(x,y,out)
    stopifnot(all(file.exists(file.path(out,c("comparison.csv","scope.csv","comparison.pdf")))))
    result
  }
  errors <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
  z <- test()
  stopifnot(sum(z$status=="Match")==7, sum(z$status=="New")==1)
  changed <- template
  changed$reads[1] <- 99
  stopifnot(sum(test(changed)$status=="Review")==1)
  changed$barcode[1] <- "BC02"
  stopifnot(errors(test(changed)))
  changed$barcode[1] <- "NB99"
  stopifnot(errors(test(changed)))
  changed <- template
  changed$share_pct[1] <- 110
  stopifnot(errors(test(changed)))
  changed <- template
  changed$median_bp <- NA
  stopifnot(sum(test(changed)$status=="New")==2)
  changed <- template
  changed[,2:5] <- NA
  stopifnot(errors(test(changed)))
  stopifnot(errors(test(obs=rbind(observed,observed[1,]))))
  message("8 comparison tests passed")
})

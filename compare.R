# HNAP 0.3.0 | Compare aggregate QC metrics with a previously reported table.
# source("compare.R"); compare_qc("results/run/summary.csv", "expected.csv", "results/check")
# Expected CSV header: barcode,reads,share_pct,mean_bp,median_bp
# Supply one row per experimental barcode. Leave unreported values blank.
# Shares are calculated over the listed barcodes, including any explicitly listed
# Unclassified row. Counts and medians are exact. Means round to 1 bp and shares
# to two decimal places, half up. No read names, paths or sequences are exported.
compare_qc <- function(summary_csv, expected_csv, out) {
  read_table <- function(p) read.csv(p, stringsAsFactors=FALSE, na.strings=c("", "NR", "NA"),
                                    strip.white=TRUE, check.names=FALSE)
  a <- read_table(summary_csv)
  e <- read_table(expected_csv)
  needed <- c("barcode","reads","share_pct","mean_bp","median_bp")
  if (!all(needed %in% names(e)) || !all(c("barcode","reads","bases","median_bp") %in% names(a)))
    stop("Check column names in the summary and expected tables.")
  normalise <- function(v) {
    v <- toupper(trimws(v))
    if (anyNA(v) || any(!grepl("^((NB|BC|BARCODE)0*[1-9][0-9]{0,2}|SINGLE|UNCLASSIFIED)$",v)))
      stop("Invalid barcode. Use NB01, BC01, barcode01, Single or Unclassified.")
    i <- grepl("[0-9]$", v)
    v[i] <- sprintf("BC%02d", as.integer(sub("^[A-Z]+", "", v[i])))
    if (anyDuplicated(v)) stop("Duplicate barcode after normalisation.")
    v
  }
  a <- a[which(a$barcode != "Total" | is.na(a$barcode)), , drop=FALSE]
  if (!nrow(e) || !nrow(a)) stop("No barcode rows to compare.")
  id <- normalise(a$barcode)
  sel <- match(normalise(e$barcode), id)
  if (anyNA(sel)) stop("An expected barcode was not found in the QC summary.")
  if (anyDuplicated(names(a)) || anyDuplicated(names(e))) stop("Duplicate column name.")
  for (key in c("reads","bases","median_bp")) {
    x <- a[[key]]
    if (!is.numeric(x) || any(!is.finite(x) | x <= 0) ||
        (key != "median_bp" && any(x != floor(x)))) stop("Invalid QC summary value.")
  }
  for (key in needed[-1]) {
    x <- e[[key]]
    if (all(is.na(x))) next
    x <- x[!is.na(x)]
    if (!is.numeric(x) || any(!is.finite(x) | x < 0, na.rm=TRUE) ||
        (key == "share_pct" && any(x > 100,na.rm=TRUE)) ||
        (key %in% c("reads","mean_bp") && any(x != floor(x), na.rm=TRUE)))
      stop("Expected positive counts, percentages, whole-bp means and numeric medians.")
  }
  if (!any(!is.na(e[needed[-1]]))) stop("No reported values to check.")
  s <- a[sel,,drop=FALSE]
  nr <- sum(s$reads)
  excluded <- sum(a$reads) - nr
  observed <- data.frame(reads=s$reads, share_pct=100*s$reads/nr,
                         mean_bp=s$bases/s$reads, median_bp=s$median_bp)
  rounded <- observed
  rounded$share_pct <- floor(10000*s$reads/nr + .5)/100
  rounded$mean_bp <- floor(observed$mean_bp + .5)
  checks <- do.call(rbind, lapply(needed[-1], function(key) {
    ref <- e[[key]]
    data.frame(barcode=e$barcode, metric=key, reported=ref, observed=observed[[key]],
               compared=rounded[[key]], status=ifelse(is.na(ref), "New",
               ifelse(ref==rounded[[key]], "Match", "Review")))
  }))
  if (file.exists(out) || !dir.create(out, recursive=TRUE, showWarnings=FALSE))
    stop("Choose a new writable output folder.")
  write.csv(checks, file.path(out,"comparison.csv"), row.names=FALSE, na="")
  write.csv(data.frame(barcode=a$barcode,reads=a$reads,in_comparison=id %in% id[sel]),
            file.path(out,"scope.csv"), row.names=FALSE)
  library(grid)
  pdf(file.path(out,"comparison.pdf"), width=960/72, height=658/72, bg="white", useDingbats=FALSE,
      title="HNAP | QC comparison")
  on.exit(dev.off())
  ink <- "#143345"; sea <- "#076F67"; muted <- "#486674"; warm <- "#AF4C25"
  fmt <- function(x) format(x, big.mark=",", scientific=FALSE, trim=TRUE)
  word <- function(x,y,text,size=12,col=ink,bold=FALSE,align="left")
    grid.text(text,x/960,1-y/658,just=c(align,"centre"),
              gp=gpar(fontsize=size,col=col,fontface=if (bold) 2 else 1))
  box <- function(x,y,w,h,col)
    grid.rect(x/960,1-y/658,w/960,h/658,just=c("left","top"),gp=gpar(col=NA,fill=col))
  n <- sum(checks$status!="New")
  ok <- sum(checks$status=="Match")
  pages <- split(seq_len(nrow(e)), ceiling(seq_len(nrow(e))/6))
  for (p in seq_along(pages)) {
    grid.newpage()
    box(0,0,960,8,sea)
    word(36,34,"HELMINTH NANOPORE ANALYSIS PLATFORM",11,sea,TRUE)
    word(924,34,"QC COMPARISON    /    v0.3.0",11,muted,TRUE,"right")
    word(36,77,"Reported and recalculated values",27,ink,TRUE)
    word(924,77,sprintf("%d of %d matched",ok,n),16,if (ok==n) sea else warm,TRUE,"right")
    box(36,110,888,85,ink)
    for (j in 1:4) {
      x <- 54+(j-1)*222
      word(x,134,c("All supplied reads","Selected reads","Other reads","Selected bases")[j],12,"#B6DCD9")
      val <- fmt(c(sum(a$reads),nr,excluded,sum(s$bases))[j])
      word(x,167,val,if(nchar(val)>13) 16 else 21,"white",TRUE)
    }
    word(36,225,"Barcode",12,ink,TRUE)
    xx <- c(312,512,715,920)
    for(k in 1:4) word(xx[k],225,c("Read count","Selected share","Mean length (bp)","Median length (bp)")[k],12,ink,TRUE,"right")
    box(36,243,888,1,"#CEE1DF")
    ids <- pages[[p]]
    gap <- min(68,270/length(ids))
    for (j in seq_along(ids)) {
      i <- ids[j]; y <- 244+(j-.5)*gap
      word(36,y,e$barcode[i],12,ink,TRUE)
      for(k in 1:4) {
        key <- needed[k+1]
        val <- observed[[key]][i]
        display <- switch(key,share_pct=sprintf("%.2f%%",rounded$share_pct[i]),
                          mean_bp=formatC(val,format="f",digits=2,big.mark=","),fmt(val))
        status <- checks$status[(k-1)*nrow(e)+i]
        prev <- e[[key]][i]
        before <- if(is.na(prev)) "Not reported" else if(k==2) sprintf("%.2f%%",prev) else fmt(prev)
        word(xx[k],y-8,display,13,ink,TRUE,"right")
        word(xx[k],y+9,paste0(before,"  /  ",status),10,
             switch(status,Match=sea,Review=warm,New=muted),FALSE,"right")
      }
      box(36,y+gap/2,888,1,"#E0EAE9")
    }
    word(36,544,"Bold numbers are recalculated. The line below shows the original figure and comparison status.",12,ink)
    word(36,568,"Counts and medians are checked exactly. Means are checked to the nearest bp and shares to two decimal places.",11,muted)
    word(36,591,"Only listed barcodes enter the share denominator. New measurements are excluded from the match count.",11,muted)
    box(36,610,888,1,"#CEE1DF")
    word(36,632,"Descriptive read QC only. Agreement does not establish target identity or genotype.",11,muted)
    word(924,632,sprintf("%d of %d",p,length(pages)),11,sea,TRUE,"right")
  }
  invisible(checks)
}

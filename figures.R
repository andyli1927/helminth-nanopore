# HNAP 0.6 | Publication figures and descriptive data from HNAP aggregate tables.
source("dashboard.R",local=TRUE)

figure_tables <- function(folder,include_unclassified=FALSE,nb_labels=FALSE) {
  stopifnot(is.logical(include_unclassified),length(include_unclassified)==1L,
            !is.na(include_unclassified),is.logical(nb_labels),length(nb_labels)==1L,!is.na(nb_labels))
  x <- dashboard_data(file.path(folder,"summary.csv"),file.path(folder,"profiles.csv"))
  a <- x$rows
  keep <- include_unclassified | a$barcode!="Unclassified"
  s <- a[keep,,drop=FALSE]
  if (!nrow(s)) stop("No selected groups. Check include_unclassified.")
  labels <- if(nb_labels) sub("^BC","NB",s$barcode) else s$barcode
  nr <- sum(s$reads); nb <- sum(s$bases)
  stats <- data.frame(group=labels,s,read_share_pct=100*s$reads/nr,
           base_share_pct=100*s$bases/nb,mean_bp=s$bases/s$reads,
           short_pct=100*s$reads_lt_1kb/s$reads,
           q20_pct=100*s$q20_bases/s$bases,q30_pct=100*s$q30_bases/s$bases)
  tab <- function(bands,lo,hi,denominator) {
    do.call(rbind,lapply(seq_len(nrow(s)),function(i) {
      v <- bands[[s$barcode[i]]]
      data.frame(group=labels[i],lower=lo,upper=hi,count=v,
                 denominator=denominator[i],percent=100*v/denominator[i])
    }))
  }
  list(groups=stats,
       lengths=tab(x$lens,c(1,seq(500,4000,500),5000),c(seq(499,3999,500),4999,NA),s$reads),
       quality=tab(x$quality,c(0,10,20,30),c(9,19,29,93),s$bases),
       totals=data.frame(supplied_reads=sum(a$reads),excluded_reads=sum(a$reads[!keep]),
             selected_reads=nr,selected_bases=nb,mean_bp=nb/nr,
             short_pct=100*sum(s$reads_lt_1kb)/nr,q20_pct=100*sum(s$q20_bases)/nb,
             q30_pct=100*sum(s$q30_bases)/nb))
}

draw_qc <- function(tables,ids,page,pages) {
  library(grid)
  d <- tables$groups[ids,]
  n <- nrow(d)
  ink <- "#132F40"; muted <- "#405969"; teal <- "#007969"; blue <- "#355A91"
  qcol <- c("#9B4627","#E9A35F","#73BFB2","#163F63")
  heat <- colorRampPalette(c("#F1F6FA","#91CDC3","#10796F","#07424D"))(101)
  fmt <- function(n) format(n,big.mark=",",trim=TRUE,scientific=FALSE)
  lab <- function(n) ifelse(n==0,"-",ifelse(n<.1,"<0.1",sprintf("%.1f",n)))
  grid.newpage()
  pushViewport(viewport(xscale=c(0,504),yscale=c(0,414)))
  on.exit(popViewport())
  tx <- function(x,y,v,size=8,col=ink,bold=FALSE,just="left")
    grid.text(v,x,414-y,default.units="native",just=c(just,"centre"),
              gp=gpar(col=col,fontsize=size,fontface=if(bold) 2 else 1))
  box <- function(x,y,w,h,col)
    grid.rect(x,414-y,w,h,default.units="native",just=c("left","top"),
              gp=gpar(fill=col,col=NA))
  panel <- function(x,y,k,name) {
    tx(x,y,k,12,ink,TRUE);tx(x+17,y,name,10,ink,TRUE)
  }
  panel(9,14,"A","Share of selected yield")
  panel(265,14,"B","Base quality distribution")
  box(10,29,10,5,teal);tx(24,32,"Reads",8)
  box(63,29,10,5,blue);tx(77,32,"Bases",8)
  for(i in 1:4){
    x <- c(266,316,376,441)[i]
    box(x,29,9,6,qcol[i]);tx(x+13,32,c("<Q10","Q10-19","Q20-29","Q30+")[i],8)
  }
  tx(205,48,"Reads",7.5,muted,TRUE,"right");tx(248,48,"Bases",7.5,muted,TRUE,"right")
  tx(493,48,"Q20+",7.5,muted,TRUE,"right")
  for(k in c(0,50,100)){
    tx(61+1.02*k,48,paste0(k,"%"),7,muted,FALSE,"centre")
    tx(319+1.32*k,48,paste0(k,"%"),7,muted,FALSE,"centre")
  }
  box(9,55,240,.6,"#CBD8DF");box(265,55,229,.6,"#CBD8DF")
  panel(9,205,"C","Read length distribution within each group")
  tx(494,205,"Reads (%)",8,muted,TRUE,"right")
  tx(9,225,"Group",7.5,muted,TRUE)
  tx(88,225,"Reads",7.5,muted,TRUE,"right")
  for(k in 1:10)tx(112+36*(k-1),225,c("<0.5","0.5","1","1.5","2","2.5","3","3.5","4","5+")[k],8,ink,TRUE,"centre")
  tx(494,225,"<1 kb",7.5,muted,TRUE,"right")
  for(j in seq_len(n)){
    r <- d[j,]; y <- 56+(j-.5)*130/n
    tx(9,y,r$group,7.5,ink,TRUE);tx(265,y,r$group,7.5,ink,TRUE)
    share <- c(r$read_share_pct,r$base_share_pct)
    for(k in 1:2){
      yy <- y+c(-6,1)[k]
      box(61,yy,102,5,"#EFF3F5")
      box(61,yy,1.02*share[k],5,c(teal,blue)[k])
      tx(c(205,248)[k],y,sprintf("%.2f%%",share[k]),7.5,ink,FALSE,"right")
    }
    q <- tables$quality$percent[tables$quality$group==r$group]
    x <- 319
    for(k in 1:4){
      box(x,y-5.5,1.32*q[k],11,qcol[k]); x <- x+1.32*q[k]
    }
    tx(493,y,sprintf("%.2f%%",r$q20_pct),7.5,ink,FALSE,"right")
    z <- 234+(j-.5)*120/n
    tx(9,z,r$group,7.5,ink,TRUE)
    tx(88,z,fmt(r$reads),if(nchar(fmt(r$reads))>8) 6 else 7.5,ink,FALSE,"right")
    v <- tables$lengths$percent[tables$lengths$group==r$group]
    for(k in seq_along(v)){
      x <- 112+36*(k-1)
      box(x-17.5,z-60/n+.7,35,120/n-1.4,heat[1+round(v[k])])
      tx(x,z,lab(v[k]),7.5,if(v[k]>=54)"white" else ink,FALSE,"centre")
    }
    tx(494,z,sprintf("%.1f%%",r$short_pct),7.5,ink,TRUE,"right")
  }
  tx(9,369,"Read length (kb)",8,ink,TRUE)
  tx(83,369,"Columns mark lower bounds after the first band. The last band includes all reads of 5 kb or longer.",7.5,muted)
  tx(9,384,"A dash denotes zero reads. Darker cells indicate larger percentages. The final column combines the first two bands.",7.5,muted)
  box(9,394,485,.55,"#CBD8DF")
  f <- tables$totals
  tx(9,404,paste0(fmt(f$selected_reads)," selected reads   /   ",fmt(f$selected_bases),
             " bases   /   ",fmt(f$excluded_reads)," unclassified reads excluded"),7.5,muted)
  if(pages>1)tx(494,404,paste(page,"of",pages),7.5,muted,TRUE,"right")
}

export_figures <- function(folder,out,include_unclassified=FALSE,nb_labels=FALSE,dpi=600) {
  if(file.exists(out))stop("Choose a new output directory.")
  stopifnot(is.numeric(dpi),length(dpi)==1L,dpi %in% c(300,600))
  t <- figure_tables(folder,include_unclassified,nb_labels)
  if(!dir.create(out,recursive=TRUE))stop("Could not create output folder.")
  for(k in names(t))write.csv(t[[k]],file.path(out,paste0(k,".csv")),row.names=FALSE,na="")
  ids <- seq_len(nrow(t$groups))
  pages <- split(ids,ceiling(ids/6))
  paint <- function(device){
    if(device=="pdf")pdf(file.path(out,"barcode-qc.pdf"),width=7,height=5.75,
                     title="Barcode yield, quality and read length",useDingbats=FALSE,bg="white")
    else png(file.path(out,"barcode-qc-%02d.png"),width=7,height=5.75,units="in",res=dpi,bg="white")
    on.exit(dev.off())
    for(i in seq_along(pages))draw_qc(t,pages[[i]],i,length(pages))
  }
  paint("pdf");paint("png")
  # Quartz may omit physical pixel density even when the image size is correct.
  if (Sys.info()[["sysname"]]=="Darwin" && nzchar(Sys.which("sips"))) {
    for(i in seq_along(pages)){
      img <- normalizePath(file.path(out,sprintf("barcode-qc-%02d.png",i)))
      status <- system2("sips",c("-s","dpiWidth",dpi,"-s","dpiHeight",dpi,shQuote(img)),stdout=FALSE)
      if(status!=0)stop("PNG density metadata could not be set.")
    }
  }
  f <- t$totals
  cap <- paste0("Barcode yield, base quality and read length for ",f$selected_reads,
    " reads (",f$selected_bases," bases). ",
    if(include_unclassified)"All supplied groups are included. " else
      paste0("The analysis excludes ",f$excluded_reads," unclassified reads. "),
    "(A) Fractions of all selected reads and bases assigned to each group. ",
    "(B) Within-group fractions of individual bases by Phred band. Q20+ includes Q20-29 and Q30+. ",
    "(C) Within-group percentages of reads by length. Each band ends before the next ",
    "lower bound. The final column gives the percentage below 1,000 bp. ",
    "Rounding may affect displayed sums. These are descriptive summaries of the supplied files.")
  writeLines(cap,file.path(out,"caption.txt"))
  writeLines(c("HNAP 0.6.0",R.version.string,paste("PNG dpi",dpi),
      "groups.csv gives per-group counts, shares and within-group metrics. Lengths are in bp.",
      "lengths.csv and quality.csv contain inclusive bounds. Blank upper means open-ended.",
      "totals.csv gives selected aggregate metrics. Mean length = selected bases / selected reads.",
      "Q20 and Q30 percentages are base-weighted. Short-read percentages are read-weighted.",
      "NB labels, when requested, replace BC prefixes for display only."),file.path(out,"methods.txt"))
  invisible(t)
}

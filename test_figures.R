source("run.R")
source("figures.R")
local({
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d,recursive=TRUE))
  input <- file.path(d,"input")
  for(i in 1:8){
    label <- if(i==8)"unclassified" else sprintf("barcode%02d",i)
    path <- file.path(input,label)
    dir.create(path,recursive=TRUE)
    writeLines(rep(c("@fixture","ACGT","+","!45I"),i),file.path(path,"a.fq"))
  }
  run <- file.path(d,"run")
  run_qc(input,out=run)
  out <- file.path(d,"figure export")
  t <- export_figures(run,out,nb_labels=TRUE,dpi=300)
  stopifnot(t$totals$selected_reads==28,t$totals$selected_bases==112,
            t$totals$excluded_reads==8,t$totals$q20_pct==50,t$totals$q30_pct==25,
            t$totals$short_pct==100,sum(t$quality$count)==112,
            sum(t$lengths$count)==28,t$groups$group[1]=="NB01",
            abs(sum(t$groups$read_share_pct)-100)<1e-8,
            figure_tables(run,TRUE)$totals$selected_reads==36)
  stopifnot(all(file.exists(file.path(out,c("barcode-qc.pdf","barcode-qc-01.png",
    "barcode-qc-02.png","totals.csv","groups.csv","quality.csv","lengths.csv","methods.txt","caption.txt")))))
  stopifnot(inherits(try(export_figures(run,out),silent=TRUE),"try-error"))
  message("Figure pagination, scope, labels, totals and output protection passed.")
})

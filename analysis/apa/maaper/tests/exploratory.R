source("analysis/apa/maaper/exploratory.R")
tables <- file.path(out,"tables")
t <- read_tsv(tables,"tandem_utr")
u <- read_tsv(tables,"replicate_usage")
p <- read_tsv(tables,"pas")
q <- read_tsv(file.path(out,"qc"),"internal_priming")
check <- function() select_events(t,u,p,q)
baseline <- check()
stopifnot(identical(baseline$counts$lengthening,c(74L,56L,55L,19L)),
          identical(baseline$counts$shortening,c(51L,36L,35L,27L)),
          nrow(baseline$audit)==1609,nrow(baseline$reps)==276,
          all(baseline$events$delta_distal_usage*baseline$events$delta_A>0),
          all(baseline$events$delta_distal_usage*baseline$events$delta_B>0),
          all(baseline$events$delta_distal_usage*baseline$events$delta_C>0))
u <- u[.N:1]
t <- t[.N:1]
stopifnot(identical(check()$events,baseline$events),identical(check()$reps,baseline$reps))
t <- t[symbol=="Desi1"]
u <- u[symbol=="Desi1"]
p <- p[symbol=="Desi1"]
q <- q[native_gene=="Desi1"]
u[,assigned_reads:=50]
stopifnot(nrow(check()$events)==1)
u[sample==samples[1],assigned_reads:=49]
stopifnot(!nrow(check()$events))
u[,assigned_reads:=50]
for(value in c(NA_real_,.5,.4)) {
  u[position==t$distal & sample==samples[2],hard_usage:=.5]
  u[position==t$distal & sample==samples[5],hard_usage:=value]
  stopifnot(!nrow(check()$events))
}
u[position==t$distal & sample==samples[5],hard_usage:=.6]
for(value in c(TRUE,NA)) {
  q[1,flagged:=value]
  stopifnot(!nrow(check()$events))
}
q[,flagged:=FALSE]
q[1,motif:=NA]
stopifnot(!nrow(check()$events))
q[1,motif:=TRUE]
for(gap in c(199L,200L)) {
  t[,proximal:=distal+gap]
  for(data in list(u,p,q)) {
    data[position!=t$distal,position:=t$proximal]
    data[,pas_id:=paste(chrom,position,strand,sep=":")]
  }
  stopifnot(nrow(check()$events)==as.integer(gap==200L))
}
cat("Biological counts, sign, matching, ordering, support, QC, spacing and empty selection passed\n")

# Synthetic coverage stays in a disposable directory, separate from biological exports.
dir <- tempfile("synthetic-")
z <- prepare(dir=dir)
cov <- rbindlist(lapply(1:2,function(i) {
  locus <- z$loci[i]
  rbindlist(lapply(1:6,function(j) {
    offset <- -600:(locus$separation_nt+200)
    total <- z$sizes$unique_primary[match(samples[j],z$sizes$sample)]
    depth <- round((25+j)*exp(-((offset+150)/80)^2)+40*exp(-((offset-locus$separation_nt+100)/60)^2))
    data.table(gene_id=locus$gene_id,sample=samples[j],chrom=locus$chrom,strand=locus$strand,
               position=locus$proximal+offset*ifelse(locus$strand=="+",1,-1),
               retained_mapped=total,cpm=depth*1e6/total)
  }))
}))
write_tsv(cov[-1],dir,"coverage")
stopifnot(inherits(try(locus_data(z,dir),silent=TRUE),"try-error"))
write_tsv(copy(cov)[1,retained_mapped:=1L],dir,"coverage")
stopifnot(inherits(try(locus_data(z,dir),silent=TRUE),"try-error"))
write_tsv(cov,dir,"coverage")
views <- locus_data(z,dir)
stopifnot(all(views[[1]][offset==0,position]==81994000),
          all(views[[1]][offset==1477,position]==81992523),
          all(views[[2]][offset==994,position]==20699880))
render(z,dir)
name <- file.path(dir,"Figure2_exploratory")
stopifnot(all(file.size(paste0(name,c(".pdf",".svg",".png","_legend.md")))>0))
if(nzchar(Sys.getenv("SYNTHETIC_PREVIEW")))
  file.copy(paste0(name,".png"),Sys.getenv("SYNTHETIC_PREVIEW"),overwrite=TRUE)
unlink(dir,recursive=TRUE)
cat("Synthetic portable coverage and three figure formats passed\n")

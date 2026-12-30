source("analysis/apa/maaper/diagnostics.R")
events <- read_tsv(directory,"exploratory_events")
reps <- read_tsv(directory,"exploratory_replicate_usage")
sizes <- read_tsv(file.path(out,"qc"),"bam_qc")
cov <- read_tsv(directory,"coverage")
x <- orient(cov,events,sizes)
# Coordinate regression only. The Cdk16 proximal window crosses an exon boundary.
raw <- integrate(x,300L,"cpm")
raw[,fraction:=distal_sum/(distal_sum+proximal_sum)]
raw[,replicate:=substring(sample,9)]
setorder(raw,sample)
changes <- raw[,.(pp=100*diff(fraction)),by=.(gene_id,replicate)]
changes <- merge(changes,events[,.(gene_id,symbol)],by="gene_id")
setorder(changes,symbol,replicate)
print(changes)
stopifnot(identical(round(changes$pp,2),c(-18.70,-15.06,-17.26,10.51,10.67,11.87)))
results <- measure(x,events,reps,"cpm")
stopifnot(identical(results$summary$eligible,c(46L,41L,30L,20L)),
          all(results$libraries[symbol=="Cdk16" & window_nt>=300,status]=="outside_terminal_exon"),
          all(is.na(results$libraries[status!="ok",distal_fraction])),
          all(results$genes[symbol=="Desi1",all_pairs_agree]),
          all(results$genes[symbol=="Cdk16" & window_nt<=200,all_pairs_agree]))
# Boundary, missing-base, zero-denominator and read-start checks.
one <- events[symbol=="Desi1"]
one[, ':='(separation_nt=200L,distal=proximal-200L)]
fixture <- copy(x[gene_id==one$gene_id & offset>=-199 & offset<=200])
fixture[, ':='(gap=200L,read_starts=as.integer(offset %in% c(-199L,0L,1L,200L)))]
fixture[offset==200L,read_starts:=2L]
test <- function(v) measure(v,one,reps[gene_id==one$gene_id],"read_starts")$libraries
stopifnot(all(test(fixture)[window_nt==200,distal_fraction]==.6),
          all(test(fixture)[window_nt==300,status]=="overlap"),
          all(test(fixture[offset!=-199])[window_nt==200,status]=="incomplete_window"),
          all(test(copy(fixture)[,read_starts:=0L])[window_nt==200,status]=="zero_signal"))
cat("Coverage benchmarks, transcript boundaries, window completeness and read starts passed\n")

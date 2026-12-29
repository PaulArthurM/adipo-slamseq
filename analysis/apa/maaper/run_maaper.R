source("analysis/apa/maaper/common.R")
output_dir <- commandArgs(TRUE)[1]
stopifnot(packageVersion("MAAPER")=="1.1.1",packageVersion("GenomicFeatures")=="1.54.1")
loadNamespace("MAAPER")
capture.output(sessionInfo(),file=file.path(output_dir,"session.txt"))
write_tsv(data.table(sample=samples,bam=bams),output_dir,"bam_order")
fit <- cfg$fit
log_path <- "logs/maaper/training.log"
training_log <- file(log_path,open="wt")
sink(training_log,type="message")
MAAPER::maaper(
  gtf=cfg$gtf, pas_annotation=readRDS(pas_file), output_dir=output_dir,
  bam_c1=bams[1:3], bam_c2=bams[4:6], read_len=fit$read_len, ncores=fit$ncores,
  num_pas_thre=fit$num_pas_thre, frac_pas_thre=fit$frac_pas_thre,
  dist_thre=fit$dist_thre, num_thre=fit$num_thre,
  run="all", subset=NULL, region="all", gtf_rds=NULL, verbose=FALSE,
  paired=TRUE, bed=FALSE
)
sink(type="message")
close(training_log)
stopifnot(file.copy(log_path,file.path(output_dir,"training.log")))

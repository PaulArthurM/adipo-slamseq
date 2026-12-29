# Run from repository root with pixi run Rscript analysis/sensitivity/mask_check.R
source("workflow/common.R")
source("workflow/multistart.R")
library(EZbakR)
out <- "results/qc/mask_check"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
args <- commandArgs(TRUE)
src <- if(length(args)) args[1] else "backup/unmasked/cB/cB.csv.gz"
stopifnot(file.exists(src))
cb <- fread(cmd=paste("gzip -dc",shQuote(src)), select=c("sample","XF","TC","nT","n"))
cb <- cb[!is.na(XF) & !XF %in% c("", "NA", "__no_feature") & !grepl("+",XF,fixed=TRUE),
         .(n=sum(n)),by=.(sample,XF,TC,nT)]
stopifnot(setequal(cb$sample,meta$sample), all(cb$TC<=cb$nT))
qc <- cb[,.(reads=sum(n),mean_T=sum(n*nT)/sum(n),conversion=sum(n*TC)/sum(n*nT)),by=sample]
masked <- fread("results/library_qc.tsv")[,.(sample,masked_reads=reads,masked_mean_T=informative_T/reads)]
check <- merge(qc,masked,by="sample")
print(check)
stopifnot(nrow(check)==15L,all(check$mean_T>check$masked_mean_T))
if(any(check$reads!=check$masked_reads)) warning("Read totals differ. Additional filtering differences are possible.")
audit <- fit_libraries(cb)
fwrite(merge(check,audit,by="sample"),file.path(out,"calibration.tsv"),sep="\t")
obj <- estimate_corrected(EZbakRData(cb,as.data.frame(meta)),audit)
extract <- function(x) as.data.table(EZget(EstimateKinetics(x),type="kinetics"))[,.(sample,XF,n,kdeg,se_log_kdeg)]
raw <- extract(obj)
norm <- extract(NormalizeForDropout(obj))
both <- merge(raw,norm,by=c("sample","XF"),suffixes=c("_raw","_normalized"))
stopifnot(nrow(both)==nrow(raw),nrow(raw)==nrow(norm))
fwrite(both,file.path(out,"unmasked.tsv.gz"),sep="\t")

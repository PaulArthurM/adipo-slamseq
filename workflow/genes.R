source("workflow/common.R")
library(EZbakR)
cb <- fread(cmd=paste("gzip -dc",shQuote(commandArgs(TRUE)[1])),
            select=c("sample","XF","TC","nT","n"))
stopifnot(setequal(cb$sample,meta$sample), all(cb$TC <= cb$nT))
cb <- cb[!is.na(XF) & !XF %in% c("", "NA", "__no_feature") & !grepl("+",XF,fixed=TRUE),
         .(n=sum(n)), by=.(sample,XF,TC,nT)]
write_table(cb[, .(reads=sum(n), informative_T=sum(n*nT), conversion=sum(n*TC)/sum(n*nT)),
               by=sample],"library_qc")
counts <- count_matrix(cb,"XF")
write_table(as.data.table(counts,keep.rownames="XF"),"counts")
source("workflow/multistart.R")
audit <- fit_libraries(cb)
write_table(audit, "multistart_qc")
obj <- estimate_corrected(EZbakRData(cb, as.data.frame(meta)), audit)
write_table(as.data.table(obj$mutation_rates[[1]])[, !"params", with=FALSE],"mutation_rates")
write_table(EZget(obj,type="fractions"),"fractions")
obj <- EstimateKinetics(obj, strategy="standard")
k <- as.data.table(EZget(obj,type="kinetics"))
write_table(k,"kinetics")

# Match the existing stability model's per-library eligibility criteria.
support <- k[, .(genes=.N, supported=sum(n >= cfg$min_reads & is.finite(log_kdeg) &
               is.finite(se_log_kdeg) & se_log_kdeg>0 & is.finite(ci_upper_thalf) &
               ci_lower_thalf>0, na.rm=TRUE)), by=.(sample,XF)]
by_day <- merge(support,meta[,.(sample,day)],by="sample")[,
          .(replicates=sum(supported>0)), by=.(XF,day)]
eligible <- by_day[,.(ok=.N==5 && all(replicates>=2)),by=XF]
write_table(support[,.(genes=sum(genes),supported=sum(supported),
                        eligible_all_days=sum(eligible$ok)),by=sample],"kinetic_support")

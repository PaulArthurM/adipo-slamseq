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
obj <- EZbakRData(cb, as.data.frame(meta))
obj <- EstimateFractions(obj, features="XF", filter_cols="XF", mutrate_populations="TC",
                         remove_multi_features=TRUE, pold_from_nolabel=FALSE,
                         strategy="standard", EBayes=TRUE)
write_table(as.data.table(obj$mutation_rates[[1]])[, !"params", with=FALSE],"mutation_rates")
write_table(EZget(obj,type="fractions"),"fractions")
obj <- EstimateKinetics(obj, strategy="standard")
k <- as.data.table(EZget(obj,type="kinetics"))
write_table(k,"kinetics")

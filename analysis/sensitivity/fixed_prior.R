# Run from repository root with pixi run Rscript analysis/sensitivity/fixed_prior.R
source("workflow/common.R")
library(EZbakR)
out <- "results/qc/fixed_prior"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rates <- fread("results/mutation_rates.tsv")
stopifnot(setequal(rates$sample,meta$sample),!anyDuplicated(rates$sample),all(rates$pnew>rates$pold))
cb <- fread(cmd="gzip -dc work/upstream/results/cB/cB.csv.gz",select=c("sample","XF","TC","nT","n"))
cb <- cb[!is.na(XF) & !XF %in% c("", "NA", "__no_feature") & !grepl("+",XF,fixed=TRUE),
         .(n=sum(n)), by=.(sample,XF,TC,nT)]
stopifnot(setequal(cb$sample,meta$sample),all(cb$TC<=cb$nT))
provider <- function(obj,populations,...) {
  stopifnot(identical(populations,"TC"))
  obj$mutation_rates <- list(TC=rates[,.(sample,pold,pnew,params=NA_real_)])
  class(obj) <- unique(c("EZbakRMutrates",class(obj)))
  obj
}
method <- getFromNamespace("EstimateFractions.EZbakRData","EZbakR")
environment(method) <- list2env(list(EstimateMutRates=provider),parent=environment(method))
fit <- function(eb) {
  obj <- method(EZbakRData(copy(cb),as.data.frame(meta)),features="XF",filter_cols="XF",
     mutrate_populations="TC",remove_multi_features=TRUE,pold_from_nolabel=FALSE,
     strategy="standard",Poisson=TRUE,EBayes=eb)
  used <- obj$mutation_rates$TC
  stopifnot(identical(used$pnew,rates$pnew),identical(used$pold,rates$pold))
  extract <- function(x) as.data.table(EZget(EstimateKinetics(x),type="kinetics"))[,.(sample,XF,kdeg)]
  raw <- extract(obj)
  adj <- extract(NormalizeForDropout(obj))
  merge(raw,adj,by=c("sample","XF"),suffixes=c("_raw","_adjusted"))
}
new <- fit(TRUE)
keycols <- c("sample","XF")
previous <- fread("results/kinetics.tsv",select=c(keycols,"kdeg"))
test <- merge(previous,new,by=keycols)
stopifnot(nrow(test)==nrow(previous),nrow(test)==nrow(new),
          isTRUE(all.equal(test$kdeg,test$kdeg_raw,tolerance=1e-6)))
fixed <- fit(FALSE)
both <- merge(new,fixed,by=keycols,suffixes=c("_EB","_fixed"))
stopifnot(nrow(both)==nrow(new),nrow(both)==nrow(fixed))
fwrite(both,file.path(out,"prior_comparison.tsv.gz"),sep="\t")

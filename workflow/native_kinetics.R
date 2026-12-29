library(data.table)

load_verified_ezbakr <- function(lib, revision) {
  lib <- normalizePath(lib)
  stamp <- fread(file.path(lib,"build.tsv"))
  stopifnot(identical(stamp[field=="revision",value],revision))
  ns <- loadNamespace("EZbakR",lib.loc=lib)
  actual <- normalizePath(getNamespaceInfo(ns,"path"))
  stopifnot(identical(actual,file.path(lib,"EZbakR")),
            as.character(getNamespaceVersion(ns))=="1.0.0")
  # Inspect the installed body without replacing it or evaluating source.
  expressions <- parse(file=file.path(lib,"Fractions.R"),keep.source=FALSE)
  definition <- Filter(function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
                         identical(x[[2]],as.name("fit_tcmm")),as.list(expressions))
  stopifnot(length(definition)==1L,
            identical(body(get("fit_tcmm",ns,inherits=FALSE)),definition[[1]][[3]][[3]],
                      ignore.srcref=TRUE))
  rbind(stamp,data.table(field=c("loaded_path","package_version","R_version"),
                        value=c(actual,as.character(getNamespaceVersion(ns)),R.version.string)))
}

read_masked_counts <- function(path,scratch,samples) {
  raw <- file.path(scratch,"cb.csv")
  on.exit(unlink(raw))
  stopifnot(system2("gzip",c("-dc",shQuote(path)),stdout=raw)==0L)
  cb <- fread(raw,select=c("sample","XF","TC","nT","n"))
  stopifnot(setequal(cb$sample,samples),all(cb$TC>=0 & cb$TC<=cb$nT & cb$n>0))
  cb <- cb[!is.na(XF) & !XF %in% c("", "NA", "__no_feature") & !grepl("+",XF,fixed=TRUE),
           .(n=sum(n)),by=.(sample,XF,TC,nT)]
  stopifnot(setequal(cb$sample,samples))
  cb
}

native_kinetics <- function(cb,meta) {
  # Match the audit's summation order. EZbakR keys a rate table without
  # params by sample, so start with metadata and counts in the same order.
  setorder(cb,sample,nT,TC)
  meta <- as.data.frame(meta[order(meta$sample),])
  support <- cb[,.(n_raw=sum(n)),by=.(sample,XF)]
  setorder(support,sample,XF)
  obj <- EZbakR::EstimateFractions(EZbakR::EZbakRData(cb,meta),
                                  features="XF",filter_cols="XF",mutrate_populations="TC",
                                  remove_multi_features=TRUE,pold_from_nolabel=FALSE,
                                  strategy="standard",Poisson=TRUE,EBayes=TRUE)
  rates <- as.data.table(obj$mutation_rates$TC)
  stopifnot(!anyDuplicated(rates$sample),setequal(rates$sample,meta$sample),
            all(rates$pnew>rates$pold & rates$pold>0 & rates$pnew<=.5))
  stopifnot(all(vapply(rates$params,function(p) plogis(min(p$p2,p$p3)),numeric(1))==rates$pold),
            all(vapply(rates$params,function(p) plogis(max(p$p2,p$p3)),numeric(1))==rates$pnew))
  rates[,high_weight:=vapply(params,function(p) {
    plogis(if (p$p2>p$p3) p$p1 else -p$p1)
  },numeric(1))]
  stopifnot(all(is.finite(rates$high_weight)))
  rates[,params:=NULL]
  extract <- function(object,type) {
    tab <- as.data.table(EZbakR::EZget(object,type=type))
    setorder(tab,sample,XF)
    stopifnot(identical(tab[,.(sample,XF)],support[,.(sample,XF)]))
    tab[,n_raw:=support$n_raw]
    tab
  }
  kinetics <- function(object) {
    extract(EZbakR::EstimateKinetics(object,strategy="standard"),"kinetics")
  }
  id <- EZbakR::EZget(obj,type="fractions",returnNameOnly=TRUE)
  settings <- obj$metadata$fractions[[id]]
  stopifnot(length(id)==1L,is.null(settings$dropout),settings$Poisson,
            settings$strategy=="standard",settings$features=="XF",settings$populations=="TC")
  raw <- extract(obj,"fractions")
  raw_k <- kinetics(obj)
  stopifnot(all(raw$n==raw$n_raw),all(raw_k$n==raw_k$n_raw))
  normalized <- EZbakR::NormalizeForDropout(obj)
  dropout <- as.data.table(normalized$metadata$fractions[[id]]$dropout)[,.(sample,pdo)]
  stopifnot(!anyDuplicated(dropout$sample),setequal(dropout$sample,meta$sample),
            all(dropout$pdo>=0 & dropout$pdo<1))
  corrected <- extract(normalized,"fractions")
  pdo <- dropout$pdo[match(raw$sample,dropout$sample)]
  for (name in c("fraction_highTC","ci_lower_fraction_highTC","ci_upper_fraction_highTC")) {
    x <- raw[[name]]
    stopifnot(isTRUE(all.equal(x/(1-pdo+x*pdo),corrected[[name]],tolerance=1e-10)))
  }
  adjusted_k <- kinetics(normalized)
  stopifnot(all(adjusted_k$n==corrected$n))
  list(rates=rates,dropout=dropout,raw_fractions=raw,raw_kinetics=raw_k,
       adjusted_fractions=corrected,adjusted_kinetics=adjusted_k)
}

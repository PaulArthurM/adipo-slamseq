library(data.table)
setDTthreads(1)
args <- commandArgs(TRUE)
out <- args[3]
reference <- args[5]
fixture <- args[6]=="test"
audit_dir <- "analysis/sensitivity/calibration_audit"
source("workflow/native_kinetics.R")
build <- load_verified_ezbakr(args[1],args[2])
fwrite(build,file.path(out,"build.tsv"),sep="\t")
meta <- fread("config/samples.tsv",select=c("sample","day","replicate","tl"))
stopifnot(nrow(meta)==15L,!anyDuplicated(meta$sample),all(meta$tl==.75),
          setequal(meta$sample,as.vector(outer(paste0("DMSO_d",c(0,1,3,5,7)),LETTERS[1:3],paste,sep="_"))))
meta[,day:=factor(paste0("d",pmax(day,0)),levels=c("d0","d1","d3","d5","d7"))]
meta[,replicate:=factor(replicate)]
cb <- read_masked_counts(args[4],out,meta$sample)
fit <- native_kinetics(cb,meta)
rm(cb)
invisible(gc())

source(file.path(audit_dir,"biology.R"))
library(limma)
keys <- c("sample","XF")
read_reference <- function(name) {
  path <- file.path(reference,name)
  if (endsWith(path,".gz")) {
    return(fread(cmd=paste("gzip -dc",shQuote(path)),tmpdir=out))
  }
  fread(path)
}

# Only the F100 columns are reference values. The old production estimates
# in the same tables are deliberately excluded.
f100 <- function(name, index, fields) {
  ref <- read_reference(name)
  cols <- paste0(fields,"_F100")
  stopifnot(all(c(index,cols) %in% names(ref)))
  setnames(ref[,c(index,cols),with=FALSE],cols,fields)
}

checks <- list()
compare <- function(label,actual,expected,index,exact=character(),absolute=1e-8,relative=1e-6) {
  stopifnot(!anyDuplicated(actual,by=index),!anyDuplicated(expected,by=index),
            !anyNA(actual[,..index]),!anyNA(expected[,..index]))
  fields <- setdiff(names(actual),index)
  stopifnot(setequal(names(actual),names(expected)))
  for (key in index) {
    if (is.factor(actual[[key]])) set(actual,j=key,value=as.character(actual[[key]]))
    if (is.factor(expected[[key]])) set(expected,j=key,value=as.character(expected[[key]]))
  }
  setorderv(actual,index)
  setorderv(expected,index)
  if (!all(vapply(index,function(key) isTRUE(all.equal(actual[[key]],expected[[key]],tolerance=0)),
                  logical(1)))) {
    missing <- expected[!actual,on=index,..index]
    extra <- actual[!expected,on=index,..index]
    write_audit(rbindlist(list(missing[,side:="missing"],extra[,side:="extra"])),
                paste0(label,"_keys.tsv"))
    stop("Key mismatch in ",label)
  }
  summary <- rbindlist(lapply(fields,function(field) {
    x <- actual[[field]]
    y <- expected[[field]]
    numeric_field <- is.numeric(x) && !field %in% exact
    bad <- is.na(x)!=is.na(y) | (!is.na(x) & !is.na(y) & x!=y)
    max_abs <- NA_real_
    if (numeric_field) {
      finite <- is.finite(x) & is.finite(y)
      delta <- abs(x[finite]-y[finite])
      if (length(delta)) max_abs <- max(delta)
      bad[finite] <- delta > absolute+relative*abs(y[finite])
      # Preserve interval boundary states even within numerical tolerance.
      if (startsWith(field,"ci_")) bad[finite] <- bad[finite] | (x[finite]==0)!=(y[finite]==0)
      if (field %in% c("stability_FDR","relative_FDR","broad_FDR","FDR") ||
          (label=="interaction" && field=="p")) {
        bad[finite] <- bad[finite] | (x[finite]<cfg$fdr)!=(y[finite]<cfg$fdr)
      }
      if (endsWith(field,"log2FC") || field=="log2_kdeg_change" || field=="fold") {
        null <- if (field=="fold") 1 else 0
        bad[finite] <- bad[finite] | sign(x[finite]-null)!=sign(y[finite]-null)
      }
    }
    if (any(bad)) {
      differences <- actual[bad,..index]
      differences[, `:=`(field=field,F100=as.character(y[bad]),patched=as.character(x[bad]))]
      fwrite(differences,file.path(out,paste0(label,"_differences.tsv")),sep="\t",
             append=file.exists(file.path(out,paste0(label,"_differences.tsv"))))
    }
    data.table(table=label,field=field,rows=length(x),max_abs=max_abs,mismatches=sum(bad))
  }))
  checks[[label]] <<- summary
  write_audit(rbindlist(checks),"validation.tsv")
}

rates <- read_reference("calibration.tsv")
stopifnot(nrow(rates)==15L,all(rates$setting=="F100" & rates$within_1e5 &
                              rates$convergence==0 & rates$factr==1e4 & rates$ndeps==1e-3 &
                              rates$maxit==100L & rates$init_weight==0 &
                              rates$init_rate1==-2 & rates$init_rate2==-6.5))
write_audit(fit$rates,"mutation_rates.tsv")
compare("rates",fit$rates,rates[,.(sample,pold,pnew,high_weight)],"sample",absolute=1e-10,relative=0)
compare("dropout",fit$dropout,f100("downstream_dropout.tsv","sample","pdo"),"sample")
write_audit(fit$dropout,"dropout.tsv")

for (label in c("raw_fractions","raw_kinetics","adjusted_fractions","adjusted_kinetics")) {
  actual <- fit[[label]]
  write_audit(actual,paste0(label,".tsv.gz"))
  fields <- setdiff(names(actual),c(keys,"n_raw"))
  expected <- f100(paste0("downstream_",label,".tsv.gz"),keys,fields)
  if (label=="raw_fractions") {
    if (!fixture) stopifnot(nrow(expected)==297153L)
    raw_support <- expected[,.(sample,XF,n_raw=n)]
  }
  expected <- merge(expected,raw_support,by=keys)
  compare(label,actual,expected,keys,exact=c("n","n_raw"))
}

stages <- c("raw","adjusted")
support_models <- lapply(stages,function(stage) run_model(fit[[paste0(stage,"_kinetics")]]))
support <- rbindlist(Map(function(model,stage) {
  model$support[,.(sample,XF,stage,n,usable,zero_lower,infinite_upper)]
},support_models,stages))
index <- c(keys,"stage")
compare("support",support,f100("support.tsv.gz",index,c("n","usable","zero_lower","infinite_upper")),
        index,exact="n")
write_audit(support[,.(observations=.N,usable=sum(usable),zero_lower=sum(zero_lower,na.rm=TRUE),
                       infinite_upper=sum(infinite_upper)),by=.(stage,sample)],"support_summary.tsv")
elig <- rbindlist(Map(function(model,stage) {
  tab <- eligibility(model)
  tab[,stage:=stage]
},support_models,stages))
index <- c("XF","stage","contrast")
compare("eligibility",elig,f100("eligibility.tsv.gz",index,c("pairs","eligible")),index,exact="pairs")
write_audit(elig[,.(genes=.N,eligible=sum(eligible)),by=.(stage,contrast)],"eligibility_summary.tsv")

models <- run_model(fit$raw_kinetics,fit=TRUE)
paired <- models$paired
paired[,day:=unname(day_label[day])]
tested <- read_reference("stability.tsv.gz")[tested_F100==TRUE]
fields <- setdiff(names(paired),c("XF","day"))
cols <- paste0(fields,"_F100")
expected <- setnames(tested[,c("XF","day",cols),with=FALSE],cols,fields)
compare("stability",paired,expected,c("XF","day"),exact="n_pairs")
overall <- read_reference("stability_overall.tsv.gz")[tested_F100==TRUE,.(XF,p=p_F100,FDR=FDR_F100)]
compare("omnibus",models$overall,overall,"XF")
write_audit(paired[,.(tested=.N,apparent=sum(call!="inconclusive"),
                      relative=sum(relative_call!="inconclusive"),robust=sum(reference_robust)),
                   by=day],"stability_summary.tsv")
write_audit(models$overall[,.(tested=.N,significant=sum(FDR<cfg$fdr,na.rm=TRUE))],"omnibus_summary.tsv")
source("analysis/sensitivity/patched_package/hallmarks.R")
report <- rbindlist(checks)
print(report[,.(fields=.N,mismatches=sum(mismatches)),by=table])
if (any(report$mismatches>0)) print(report[mismatches>0])
stopifnot(all(report$mismatches==0))
cat("Patched native EZbakR matches F100 across all validation checks.\n")

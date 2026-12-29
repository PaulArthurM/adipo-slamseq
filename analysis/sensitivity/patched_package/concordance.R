# The native run is the independent repeat. Biological results below use
# the preserved first run, not the repeat or the historical production fit.
source("analysis/sensitivity/patched_package/native_run.R")
saved <- args[7]
read_saved <- function(name) {
  path <- file.path(saved,name)
  if (endsWith(path,".gz")) return(fread(cmd=paste("gzip -dc",shQuote(path)),tmpdir=out))
  fread(path)
}
prior_build <- read_saved("build.tsv")
identity_fields <- c("revision","archive_sha256","patch_sha256","original_sha256","patched_sha256",
                     "lock_sha256","package_version")
stopifnot(!anyDuplicated(prior_build$field),all(identity_fields %in% prior_build$field),
          identical(prior_build$value[match(identity_fields,prior_build$field)],
                    build$value[match(identity_fields,build$field)]))
write_audit(data.table(field=c("saved_run","reference","comparison","repeat"),
                       value=c(basename(saved),"F100","native minus F100","independent native fit")),
            "provenance.tsv")

# Compare at the precision actually written to the original TSV files.
repeat_check <- function(name, original, index) {
  path <- file.path(out,"repeat.tmp")
  fwrite(fit[[name]],path,sep="\t",na="NA")
  again <- fread(path)
  unlink(path)
  stopifnot(setequal(names(original),names(again)), !anyDuplicated(original,by=index),
            !anyDuplicated(again,by=index),!anyNA(original[,..index]),!anyNA(again[,..index]))
  setorderv(original,index)
  setorderv(again,index)
  stopifnot(all(vapply(index,function(k) identical(original[[k]],again[[k]]),logical(1))))
  rbindlist(lapply(setdiff(names(original),index),function(field) {
    a <- original[[field]]
    b <- again[[field]]
    changed <- is.na(a)!=is.na(b) | (!is.na(a) & !is.na(b) & a!=b)
    finite <- is.finite(a) & is.finite(b)
    largest <- if (any(finite & changed)) which.max(abs(b-a)) else NA_integer_
    data.table(table=name,field=field,rows=length(a),different=sum(changed),
               nonfinite_changes=sum(changed & !finite),
               max_abs=if (any(finite)) max(abs(b[finite]-a[finite])) else NA_real_,
               max_sample=original$sample[largest],
               max_XF=if ("XF" %in% index) original$XF[largest] else NA_character_)
  }))
}
native <- list(rates=read_saved("mutation_rates.tsv"),dropout=read_saved("dropout.tsv"))
repeats <- list(repeat_check("rates",native$rates,"sample"),
                repeat_check("dropout",native$dropout,"sample"))
for (name in c("raw_fractions","adjusted_fractions","raw_kinetics","adjusted_kinetics")) {
  native[[name]] <- read_saved(paste0(name,".tsv.gz"))
  repeats[[name]] <- repeat_check(name,native[[name]],keys)
}
reproducibility <- rbindlist(repeats)
write_audit(reproducibility,"repeat_summary.tsv")
cat("Independent repeat, differing serialized values:",sum(reproducibility$different),"\n")
rm(fit)
invisible(gc())

# Full joins make membership changes visible. Only shared observations
# enter numerical summaries. Absence is never interpreted as a zero rate.
changes <- list()
join_review <- function(label,actual,expected,index) {
  stopifnot(!anyDuplicated(actual,by=index),!anyDuplicated(expected,by=index),
            !anyNA(actual[,..index]),!anyNA(expected[,..index]))
  actual <- copy(actual)
  expected <- copy(expected)
  actual[,in_native:=TRUE]
  expected[,in_F100:=TRUE]
  result <- merge(actual,expected,by=index,all=TRUE,suffixes=c("_native","_F100"))
  result[,status:=fcase(is.na(in_native),"lost",is.na(in_F100),"gained",default="shared")]
  changes[[label]] <<- result[status!="shared",c(index,"status"),with=FALSE][,table:=label]
  result
}
signed_summary <- function(values) {
  x <- values[is.finite(values)]
  if (!length(x)) return(list(n=0L,mean_delta=NA_real_,median_delta=NA_real_,max_abs=NA_real_,
                              positive=0L,negative=0L))
  list(n=length(x),mean_delta=mean(x),median_delta=median(x),max_abs=max(abs(x)),
       positive=sum(x>0),negative=sum(x<0))
}
rate_review <- merge(native$rates,read_reference("calibration.tsv")[,.(sample,pold,pnew,high_weight)],
                     by="sample",suffixes=c("_native","_F100"))
stopifnot(nrow(rate_review)==15L,!anyDuplicated(rate_review$sample))
write_audit(rate_review,"calibration.tsv")

stages <- c("raw","adjusted")
bias <- list()
for (stage in stages) {
  for (kind in c("fractions","kinetics")) {
    label <- paste(stage,kind,sep="_")
    field <- if (kind=="fractions") "fraction_highTC" else "log_kdeg"
    ref <- f100(paste0("downstream_",label,".tsv.gz"),keys,field)
    x <- join_review(label,native[[label]][,c(keys,field),with=FALSE],ref,keys)
    x <- x[status=="shared"]
    x[,delta:=get(paste0(field,"_native"))-get(paste0(field,"_F100"))]
    bias[[label]] <- x[,signed_summary(delta),by=sample][,table:=label]
  }
}
signed <- merge(rbindlist(bias),meta[,.(sample,day=day_label[as.character(day)],replicate)],by="sample")
write_audit(signed,"signed_differences.tsv")
write_audit(signed[,.(libraries=.N,positive_medians=sum(median_delta>0,na.rm=TRUE),
                      negative_medians=sum(median_delta<0,na.rm=TRUE),
                      median_of_medians=median(median_delta,na.rm=TRUE),max_abs=max(max_abs,na.rm=TRUE)),
                   by=table],"bias_summary.tsv")

support_models <- lapply(stages,function(stage) run_model(native[[paste0(stage,"_kinetics")]]))
elig <- rbindlist(Map(function(model,stage) {
  tab <- eligibility(model)
  tab[,stage:=stage]
},support_models,stages))
index <- c("XF","stage","contrast")
elig <- join_review("eligibility",elig,f100("eligibility.tsv.gz",index,c("pairs","eligible")),index)
elig[, `:=`(native_ok=eligible_native %in% TRUE,reference_ok=eligible_F100 %in% TRUE)]
write_audit(elig[,.(F100=sum(reference_ok),native=sum(native_ok),shared=sum(native_ok & reference_ok),
                    gained=sum(native_ok & !reference_ok),lost=sum(reference_ok & !native_ok)),
                 by=.(stage,contrast)],"eligibility_summary.tsv")
write_audit(elig[native_ok!=reference_ok | (status=="shared" & pairs_native!=pairs_F100)],
            "eligibility_changes.tsv")

# Fit the unchanged production model on the saved native estimates alone.
models <- run_model(native$raw_kinetics,fit=TRUE)
paired <- models$paired
paired[,day:=unname(day_label[day])]
fields <- c("n_pairs","halflife_log2FC","stability_FDR","call","relative_halflife_log2FC",
            "relative_FDR","relative_call","reference_robust")
prior <- read_reference("stability.tsv.gz")[tested_F100==TRUE]
cols <- paste0(fields,"_F100")
prior <- setnames(prior[,c("XF","day",cols),with=FALSE],cols,fields)
paired <- join_review("stability",paired[,c("XF","day",fields),with=FALSE],prior,c("XF","day"))
paired[,shared:=status=="shared"]
paired[,changed:=!shared | call_native!=call_F100 | relative_call_native!=relative_call_F100 |
                    reference_robust_native!=reference_robust_F100 | n_pairs_native!=n_pairs_F100]
effects <- function(measure,effect,fdr,call) {
  x <- copy(paired)
  a <- x[[paste0(effect,"_native")]]
  b <- x[[paste0(effect,"_F100")]]
  qa <- x[[paste0(fdr,"_native")]]
  qb <- x[[paste0(fdr,"_F100")]]
  x[, `:=`(delta=a-b,reverse=a*b<0,hit_native=is.finite(qa) & qa<cfg$fdr,
           hit_F100=is.finite(qb) & qb<cfg$fdr,call_change=get(paste0(call,"_native"))!=get(paste0(call,"_F100")))]
  x[,significant_reversal:=shared & reverse & hit_native & hit_F100]
  paired[, (paste0(measure,"_significant_reversal")):=x$significant_reversal]
  paired[,changed:=changed | (shared & (x$hit_native!=x$hit_F100 |
                                        (x$reverse & (x$hit_native | x$hit_F100))))]
  x[,.(measure=measure,shared=sum(shared),gained=sum(status=="gained"),lost=sum(status=="lost"),
       calls_changed=sum(shared & call_change),significant_native=sum(hit_native),significant_F100=sum(hit_F100),
       significance_gained=sum(shared & hit_native & !hit_F100),
       significance_lost=sum(shared & !hit_native & hit_F100),
       reversals=sum(shared & reverse),significant_reversals=sum(significant_reversal),
       median_delta=median(delta[shared]),max_abs=max(abs(delta[shared]))),by=day]
}
stability <- rbindlist(list(effects("apparent","halflife_log2FC","stability_FDR","call"),
                            effects("relative","relative_halflife_log2FC","relative_FDR","relative_call")))
write_audit(stability,"stability_summary.tsv")
write_audit(paired[changed==TRUE],"stability_changes.tsv")
previous <- read_reference("stability_overall.tsv.gz")[tested_F100==TRUE,.(XF,p=p_F100,FDR=FDR_F100)]
overall <- join_review("omnibus",models$overall,previous,"XF")
overall[, `:=`(hit_native=is.finite(FDR_native) & FDR_native<cfg$fdr,
              hit_F100=is.finite(FDR_F100) & FDR_F100<cfg$fdr)]
write_audit(overall[,.(shared=sum(status=="shared"),gained=sum(status=="gained"),lost=sum(status=="lost"),
                       significant_F100=sum(hit_F100),significant_native=sum(hit_native),
                       significance_gained=sum(status=="shared" & hit_native & !hit_F100),
                       significance_lost=sum(status=="shared" & hit_F100 & !hit_native))],
            "omnibus_summary.tsv")
write_audit(overall[status!="shared" | hit_native!=hit_F100],"omnibus_changes.tsv")
source("analysis/sensitivity/patched_package/concordance_hallmarks.R")
write_audit(rbindlist(changes,fill=TRUE),"membership_changes.tsv")
print(stability)

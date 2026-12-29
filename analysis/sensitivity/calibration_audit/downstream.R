# Use the production provider and native EB methods. The fixture substitutes
# only the namespace lookup with the verified source loaded in memory.
calibrate <- estimate_corrected
if (fixture) {
  environment(calibrate) <- list2env(list(getFromNamespace=function(name,ns) {
    stopifnot(ns=="EZbakR")
    get(name,package,inherits=FALSE)
  }), parent=environment(calibrate))
}

keys <- c("sample","XF")
candidate_label <- if (mode=="f100") "F100" else "B"
candidate_setting <- if (mode=="f100") "F100" else "F111"
extract_table <- function(obj, type) {
  tab <- as.data.table(package$EZget(obj,type=type))
  stopifnot(!anyDuplicated(tab,by=keys), !anyNA(tab[, ..keys]),
            setequal(tab$sample,samples))
  setorderv(tab,keys)
  tab
}

fit_branch <- function(genes, rates) {
  stopifnot(!anyDuplicated(rates$sample),setequal(rates$sample,samples),
            all(rates$pnew>rates$pold),all(rates$pold>0))
  obj <- calibrate(package$EZbakRData(copy(genes),as.data.frame(meta)),rates)
  raw <- extract_table(obj,"fractions")
  fraction_id <- package$EZget(obj,type="fractions",returnNameOnly=TRUE)
  stopifnot(length(fraction_id)==1L,is.null(obj$metadata$fractions[[fraction_id]]$dropout))
  raw_kinetics <- extract_table(package$EstimateKinetics(obj,strategy="standard"),"kinetics")
  adjusted <- package$NormalizeForDropout(obj)
  correction <- as.data.table(adjusted$metadata$fractions[[fraction_id]]$dropout)
  stopifnot(!anyDuplicated(correction$sample),setequal(correction$sample,samples),
            all(is.finite(correction$pdo)),all(correction$pdo>=0 & correction$pdo<1))
  fractions <- extract_table(adjusted,"fractions")
  stopifnot(identical(raw[, ..keys],fractions[, ..keys]))
  pdo <- correction$pdo[match(raw$sample,correction$sample)]
  expected <- raw$fraction_highTC/(1-pdo+raw$fraction_highTC*pdo)
  stopifnot(isTRUE(all.equal(expected,fractions$fraction_highTC,tolerance=1e-10)))
  kinetics <- extract_table(package$EstimateKinetics(adjusted,strategy="standard"),"kinetics")
  stopifnot(all(c("kdeg","thalf","se_log_kdeg","ci_lower_kdeg","ci_upper_kdeg",
                  "ci_lower_thalf","ci_upper_thalf","n") %in% names(kinetics)),
            all(c("fraction_highTC","se_logit_fraction_highTC","ci_lower_fraction_highTC",
                  "ci_upper_fraction_highTC","n") %in% names(fractions)))
  list(raw_fractions=raw,raw_kinetics=raw_kinetics,adjusted_fractions=fractions,
       adjusted_kinetics=kinetics,dropout=correction[,.(sample,pdo)])
}

compare_tables <- function(reference, candidate, label, keep_detail=TRUE) {
  stopifnot(setequal(names(reference),names(candidate)),!anyDuplicated(reference,by=keys),
            !anyDuplicated(candidate,by=keys))
  setorderv(reference,keys)
  setorderv(candidate,keys)
  stopifnot(identical(reference[, ..keys],candidate[, ..keys]))
  fields <- setdiff(names(reference),keys)
  stopifnot(all(vapply(reference[, ..fields],is.numeric,logical(1))),
            all(vapply(candidate[, ..fields],is.numeric,logical(1))))
  detail <- copy(reference[, ..keys])
  stats <- rbindlist(lapply(fields,function(field) {
    a <- reference[[field]]
    b <- candidate[[field]]
    finite <- is.finite(a) & is.finite(b)
    delta <- rep(NA_real_,length(a))
    delta[finite] <- b[finite]-a[finite]
    abs_delta <- abs(delta[finite])
    relative <- abs(delta[finite & a!=0]/a[finite & a!=0])
    max_abs <- if (length(abs_delta)) max(abs_delta) else NA_real_
    largest <- if (length(abs_delta)) which.max(abs(delta)) else NA_integer_
    if (keep_detail) {
      detail[[paste0(field,"_production")]] <<- a
      detail[[paste0(field,"_",candidate_label)]] <<- b
      detail[[paste0(field,"_delta")]] <<- delta
    }
    data.table(table=label,field=field,rows=length(a),finite_pairs=sum(finite),
               missing_production=sum(is.na(a)),missing_B=sum(is.na(b)),
               missing_changed=sum(is.na(a)!=is.na(b)),
               infinite_production=sum(is.infinite(a)),infinite_B=sum(is.infinite(b)),
               infinite_changed=sum(is.infinite(a)!=is.infinite(b)),
               zero_production=sum(a==0,na.rm=TRUE),zero_B=sum(b==0,na.rm=TRUE),
               zero_changed=sum((a==0)!=(b==0),na.rm=TRUE),
               median_abs=if (length(abs_delta)) median(abs_delta) else NA_real_,
               p95_abs=if (length(abs_delta)) unname(quantile(abs_delta,.95)) else NA_real_,
               max_abs=max_abs,max_relative=if (length(relative)) max(relative) else NA_real_,
               max_sample=reference$sample[largest],max_XF=reference$XF[largest])
  }))
  if (candidate_label=="F100") setnames(stats,sub("_B$","_F100",names(stats)))
  list(detail=detail,stats=stats)
}

production_rates <- saved[,.(sample,pold=saved_pold,pnew=saved_pnew)]
selected <- factorial[setting==candidate_setting]
stopifnot(nrow(selected)==15L,all(selected$convergence==0),!anyDuplicated(selected$sample),
          setequal(selected$sample,samples))
if (mode=="f100") {
  stopifnot(all(selected$factr==1e4 & selected$ndeps==1e-3 & selected$maxit==100L),
            all(selected$within_1e5),all(selected$init_weight==0 & selected$init_rate1==-2 &
                                        selected$init_rate2==-6.5))
  for (i in seq_len(nrow(selected))) {
    row <- selected[i]
    x <- ordered(c(row$final_weight,row$final_rate1,row$final_rate2))
    stopifnot(max(abs(plogis(x)-c(row$high_weight,row$pnew,row$pold)))<1e-10)
  }
  fwrite(selected,file.path(out,"calibration.tsv"),sep="\t",na="NA")
}
candidate_rates <- selected[,.(sample,pold,pnew)]
production <- fit_branch(genes,production_rates)
for (type in c("fractions","kinetics")) {
    current <- production[[paste0("raw_",type)]]
    path <- file.path("results",paste0(type,".tsv"))
    if (fixture) {
      path <- file.path(out,paste0(type,".tsv"))
      fwrite(current,path,sep="\t",na="NA")
    }
    archive <- fread(path)
    parity <- compare_tables(archive,current,paste0("saved_",type),keep_detail=FALSE)$stats
    fwrite(parity,file.path(out,paste0("parity_",type,".tsv")),sep="\t",na="NA")
    stopifnot(all(parity$missing_changed==0),all(parity$infinite_changed==0),
              all(parity$zero_changed==0),all(parity[field=="n",max_abs]==0))
    for (field in setdiff(names(current),keys)) {
      stopifnot(isTRUE(all.equal(archive[[field]],current[[field]],tolerance=1e-6)))
    }
}
candidate <- fit_branch(genes,candidate_rates)
stopifnot(identical(production$raw_fractions$n,candidate$raw_fractions$n))
dropout <- merge(production$dropout,candidate$dropout,by="sample",suffixes=c("_production","_B"))
dropout[,delta := pdo_B-pdo_production]
if (mode=="f100") setnames(dropout,"pdo_B","pdo_F100")
fwrite(dropout,file.path(out,"downstream_dropout.tsv"),sep="\t",na="NA")
metrics <- list()
for (label in setdiff(names(production),"dropout")) {
  comparison <- compare_tables(production[[label]],candidate[[label]],label)
  metrics[[label]] <- comparison$stats
  fwrite(comparison$detail,file.path(out,paste0("downstream_",label,".tsv.gz")),sep="\t",na="NA")
}
downstream_summary <- rbindlist(metrics)
fwrite(downstream_summary,file.path(out,"downstream_summary.tsv"),sep="\t",na="NA")
print(downstream_summary[field %in% c("fraction_highTC","kdeg","thalf","se_log_kdeg"),
                         .(table,field,finite_pairs,median_abs,max_abs,infinite_changed)])

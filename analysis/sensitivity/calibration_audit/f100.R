source(file.path(audit_dir,"biology.R"))

compare_support <- function(stage) {
  field <- paste0(stage,"_kinetics")
  ref <- run_model(production[[field]])
  alt <- run_model(candidate[[field]])
  support <- merge(ref$support,alt$support,by=c("sample","XF","day","replicate"),
                   suffixes=c("_production","_F100"))
  stopifnot(nrow(support)==nrow(ref$support),nrow(support)==nrow(alt$support))
  support[, `:=`(stage=stage,day=unname(day_label[as.character(day)]),
                changed=usable_production!=usable_F100)]
  elig <- merge(eligibility(ref),eligibility(alt),by=c("XF","contrast"),
                suffixes=c("_production","_F100"))
  elig[,stage:=stage]
  list(support=support,eligibility=elig)
}
stages <- c("raw","adjusted")
checks <- lapply(stages,compare_support)
support <- rbindlist(lapply(checks,`[[`,"support"))
eligible <- rbindlist(lapply(checks,`[[`,"eligibility"))
write_audit(support,"support.tsv.gz")
write_audit(support[,.(observations=.N,production=sum(usable_production),F100=sum(usable_F100),
                       gained=sum(!usable_production & usable_F100),lost=sum(usable_production & !usable_F100),
                       lower_zero_changed=sum(zero_lower_production!=zero_lower_F100,na.rm=TRUE),
                       upper_infinite_changed=sum(infinite_upper_production!=infinite_upper_F100),
                       support_and_zero_changed=sum(changed & zero_lower_production!=zero_lower_F100,na.rm=TRUE),
                       support_and_infinite_changed=sum(changed & infinite_upper_production!=infinite_upper_F100)),
                    by=.(stage,sample,day,replicate)],"support_summary.tsv")
write_audit(eligible,"eligibility.tsv.gz")
eligibility_summary <- eligible[,.(genes=.N,production=sum(eligible_production),F100=sum(eligible_F100),
                                   gained=sum(!eligible_production & eligible_F100),
                                   lost=sum(eligible_production & !eligible_F100),
                                   pair_count_changed=sum(pairs_production!=pairs_F100,na.rm=TRUE)),
                                by=.(stage,contrast)]
write_audit(eligibility_summary,"eligibility_summary.tsv")

# Resolve the same historical symbols through versioned M25 IDs. Only
# unambiguous 15-library matches are admissible for the fixed memberships.
map_members <- function() {
  if (fixture) {
    symbols <- sprintf("G%03d",1:40)
    symbols[1] <- "Adipoq"
    members <- data.table(symbol=c(symbols[1:20],symbols[18:40]),
                          group=rep(c("Adipogenesis","EMT"),c(20,23)))
    annotation <- data.table(XF=sprintf("G%03d",1:40),symbol=symbols)
  } else {
    members <- fread("reference/figure1/historical/genes.tsv")
    setnames(members,c("values","ind"),c("symbol","group"))
    stopifnot(nrow(members[group=="Adipogenesis"])==181L,nrow(members[group=="EMT"])==127L)
    gtf <- fread(cmd="awk -F '\t' '$3==\"gene\" {print $9}' work/refs/gencode.vM25.annotation.gtf",
                 sep="\t",quote="",header=FALSE,tmpdir=out)
    annotation <- unique(gtf[,.(XF=sub('.*gene_id "([^"]+)".*','\\1',V1),
                                 symbol=sub('.*gene_name "([^"]+)".*','\\1',V1))])
  }
  stopifnot(!anyDuplicated(members,by=c("symbol","group")),
            length(intersect(members[group=="Adipogenesis",symbol],members[group=="EMT",symbol]))==3L,
            "Adipoq" %in% members$symbol)
  complete <- production$raw_kinetics[, .N,by=XF][N==15L,XF]
  mapping <- annotation[XF %in% complete & symbol %in% members$symbol]
  stopifnot(!anyDuplicated(mapping$symbol), !anyDuplicated(mapping$XF),
            setequal(mapping$symbol,members$symbol))
  merge(members,mapping,by="symbol")
}
members <- map_members()
set_eligibility <- merge(eligible,members,by="XF",allow.cartesian=TRUE)
write_audit(set_eligibility[,.(genes=.N,production=sum(eligible_production),F100=sum(eligible_F100),
                               gained=sum(!eligible_production & eligible_F100),
                               lost=sum(eligible_production & !eligible_F100)),
                            by=.(stage,group,contrast)],"hallmark_eligibility.tsv")
hallmark_data <- rbindlist(lapply(stages,function(stage) {
  field <- paste0(stage,"_kinetics")
  ref <- production[[field]][XF %in% members$XF]
  alt <- candidate[[field]][XF %in% members$XF]
  pair <- merge(ref,alt,by=keys,suffixes=c("_production","_F100"))
  pair <- merge(pair,members,by="XF",allow.cartesian=TRUE)
  pair <- merge(pair,meta[,.(sample,day,replicate)],by="sample")
  stopifnot(nrow(pair)==15L*nrow(members),all(is.finite(pair$kdeg_production)),
            all(is.finite(pair$kdeg_F100)),all(pair$kdeg_production>0 & pair$kdeg_F100>0))
  pair[, `:=`(stage=stage,day=unname(day_label[as.character(day)]))]
  pair
}))
write_audit(hallmark_data[,.(stage,group,symbol,XF,sample,day,replicate,kdeg_production,kdeg_F100,
                             delta_kdeg=kdeg_F100-kdeg_production)],"hallmark_genes.tsv.gz")
adipoq <- hallmark_data[symbol=="Adipoq"]
for (st in stages) {
  field <- paste0(st,"_fractions")
  for (branch in c("production","F100")) {
    values <- if (branch=="production") production[[field]] else candidate[[field]]
    values <- values[XF==adipoq$XF[1]]
    stopifnot(nrow(values)==15L)
    for (name in grep("fraction_highTC",names(values),value=TRUE)) {
      adipoq[stage==st,(paste0(name,"_",branch)):=values[[name]][match(sample,values$sample)]]
    }
  }
}
for (name in sub("_production$","",grep("_production$",names(adipoq),value=TRUE))) {
  a <- adipoq[[paste0(name,"_production")]]
  b <- adipoq[[paste0(name,"_F100")]]
  set(adipoq,j=paste0(name,"_delta"),value=ifelse(is.finite(a) & is.finite(b),b-a,NA_real_))
}
adipoq[, `:=`(lower_zero_changed=(ci_lower_kdeg_F100==0)!=(ci_lower_kdeg_production==0),
              upper_infinite_changed=is.infinite(ci_upper_thalf_F100)!=is.infinite(ci_upper_thalf_production))]
write_audit(adipoq,"adipoq.tsv")
medians <- hallmark_data[,.(members=.N,production=median(kdeg_production),F100=median(kdeg_F100)),
                         by=.(stage,group,day,replicate)]
medians[,delta:=F100-production]
write_audit(medians,"hallmark_medians.tsv")

series <- rbindlist(lapply(stages,function(st) {
  x <- medians[stage==st & day %in% c(1L,3L)]
  pair <- merge(interaction(x,"production"),interaction(x,"F100"),by="replicate",
                suffixes=c("_production","_F100"))
  stopifnot(nrow(pair)==3L)
  pair[,.(stage=st,replicate,production=fold_production,F100=fold_F100,
          delta_log2=log2(fold_F100/fold_production),
          direction_changed=sign(fold_production-1)!=sign(fold_F100-1))]
}))
write_audit(series,"hallmark_series.tsv")
interaction_summary <- series[, {
  a <- summarize_fold(production)
  b <- summarize_fold(F100)
  .(production=a["fold"],F100=b["fold"],delta_log2=log2(b["fold"]/a["fold"]),
    lower_production=a["lower"],upper_production=a["upper"],lower_F100=b["lower"],upper_F100=b["upper"],
    p_production=a["p"],p_F100=b["p"],direction_changed=sign(a["fold"]-1)!=sign(b["fold"]-1),
    significance_changed=(a["p"]<.05)!=(b["p"]<.05))
},by=stage]
write_audit(interaction_summary,"hallmark_interaction.tsv")
print(interaction_summary)

if (requireNamespace("limma",quietly=TRUE)) {
  suppressPackageStartupMessages(library(limma))
  source(file.path(audit_dir,"stability.R"))
} else if (!fixture) {
  stop("The locked limma dependency is required for the production stability comparison")
} else {
  message("Synthetic test skipped stability fitting because limma is unavailable")
}

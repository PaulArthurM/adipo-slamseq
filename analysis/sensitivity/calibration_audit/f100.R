# Keep displayed dates separate from the internal model factors.
day_label <- c(d0=-2L,d1=1L,d3=3L,d5=5L,d7=7L)
write_audit <- function(tab,name) {
  fwrite(tab,file.path(out,name),sep="\t",na="NA")
}
cfg <- if (fixture) list(min_reads=30,min_fold=1.5,fdr=.05) else {
  params <- fread("work/parameters.tsv")
  as.list(setNames(params$value,params$name))
}
days <- levels(meta$day)[-1]
design <- ~ replicate + day
coldata <- as.data.frame(meta)
rownames(coldata) <- meta$sample

# Evaluate the unchanged kinetic section of the production model in an
# isolated environment. The only input and output hooks are in memory.
model_code <- parse(file="workflow/models.R",keep.source=FALSE)
start <- which(vapply(model_code,identical,logical(1),quote(k <- fread("results/kinetics.tsv"))))
end_support <- which(vapply(model_code,function(x) {
  is.call(x) && identical(x[[1]],as.name("<-")) && identical(x[[2]],as.name("eligible"))
},logical(1)))
stopifnot(length(start)==1L,length(end_support)==1L,start<end_support)
run_model <- function(kinetics, fit=FALSE) {
  env <- new.env(parent=globalenv())
  env$fread <- function(path) {
    stopifnot(path=="results/kinetics.tsv")
    copy(kinetics)
  }
  env$write_table <- function(x,name) {
    stopifnot(name %in% c("stability_support","reference_shifts","paired_changes",
                          "stability","stability_overall"))
    if (name %in% c("stability","stability_overall")) env[[name]] <- copy(x)
  }
  last <- if (fit) length(model_code) else end_support
  for (i in start:last) eval(model_code[[i]],env)
  if (fit) return(list(paired=env$stability,overall=env$stability_overall))
  support <- env$k[,.(sample,XF,day,replicate,n,usable=usable %in% TRUE,
                      zero_lower=ci_lower_kdeg==0,infinite_upper=is.infinite(ci_upper_thalf))]
  list(support=support,eligible=env$eligible)
}

eligibility <- function(model) {
  s <- model$support
  genes <- unique(s$XF)
  paired <- function(from,to) {
    reference <- s[day==from & usable==TRUE,.(XF,replicate)]
    target <- s[day==to & usable==TRUE,.(XF,replicate)]
    count <- merge(reference,target,by=c("XF","replicate"))[, .(pairs=.N),by=XF]
    result <- count[data.table(XF=genes),on="XF"]
    result[is.na(pairs),pairs:=0L]
    result[,.(XF,contrast=paste(day_label[to],"vs",day_label[from]),pairs,eligible=pairs>=2L)]
  }
  result <- rbindlist(c(lapply(days,function(day) paired("d0",day)),list(paired("d1","d3"))))
  complete <- s[usable==TRUE,.N,by=XF][N==15L,XF]
  rbindlist(list(result,
                 data.table(XF=genes,contrast="five_days",pairs=NA_integer_,eligible=genes %in% model$eligible),
                 data.table(XF=genes,contrast="all_15",pairs=NA_integer_,eligible=genes %in% complete)))
}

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

interaction <- function(x,field) {
  z <- dcast(x,replicate~day+group,value.var=field)
  stopifnot(nrow(z)==3L,setequal(z$replicate,c("A","B","C")))
  z[,.(replicate,fold=(`3_EMT`/`3_Adipogenesis`)/(`1_EMT`/`1_Adipogenesis`))]
}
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
  summarize_fold <- function(fold) {
    y <- log2(fold)
    mean_log <- mean(y)
    half <- qt(.975,df=2)*sd(y)/sqrt(3)
    c(fold=2^mean_log,lower=2^(mean_log-half),upper=2^(mean_log+half),
      p=2*pt(-abs(mean_log)/(sd(y)/sqrt(3)),df=2))
  }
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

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

interaction <- function(x,field) {
  z <- dcast(x,replicate~day+group,value.var=field)
  stopifnot(nrow(z)==3L,setequal(z$replicate,c("A","B","C")))
  z[,.(replicate,fold=(`3_EMT`/`3_Adipogenesis`)/(`1_EMT`/`1_Adipogenesis`))]
}

summarize_fold <- function(fold) {
  y <- log2(fold)
  mean_log <- mean(y)
  half <- qt(.975,df=2)*sd(y)/sqrt(3)
  c(fold=2^mean_log,lower=2^(mean_log-half),upper=2^(mean_log+half),
    p=2*pt(-abs(mean_log)/(sd(y)/sqrt(3)),df=2))
}

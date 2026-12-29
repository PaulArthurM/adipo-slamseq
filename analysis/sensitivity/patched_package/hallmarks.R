# Use the reviewed F100 mapping, including the three overlapping genes.
previous <- read_reference("hallmark_genes.tsv.gz")
members <- unique(previous[,.(group,symbol,XF)])
stopifnot(!anyDuplicated(members,by=c("group","symbol")),
          !anyDuplicated(members,by=c("group","XF")),
          length(intersect(members[group=="Adipogenesis",XF],members[group=="EMT",XF]))==3L,
          nrow(members[symbol=="Adipoq"])==1L)
if (!fixture) {
  stopifnot(nrow(members[group=="Adipogenesis"])==181L,nrow(members[group=="EMT"])==127L)
}
hallmarks <- rbindlist(lapply(c("raw","adjusted"),function(stage) {
  k <- fit[[paste0(stage,"_kinetics")]][XF %in% members$XF]
  x <- merge(k,members,by="XF",allow.cartesian=TRUE)
  x <- merge(x,meta[,.(sample,day,replicate)],by="sample")
  stopifnot(nrow(x)==15L*nrow(members),all(is.finite(x$kdeg) & x$kdeg>0))
  x[, `:=`(stage=stage,day=unname(day_label[as.character(day)]))]
}))
index <- c("stage","group","symbol","XF","sample","day","replicate")
reference_rates <- previous[,c(index,"kdeg_F100"),with=FALSE]
setnames(reference_rates,"kdeg_F100","kdeg")
compare("hallmarks",hallmarks[,c(index,"kdeg"),with=FALSE],reference_rates,index)
medians <- hallmarks[,.(members=.N,rate=median(kdeg)),by=.(stage,group,day,replicate)]
index <- c("stage","group","day","replicate")
compare("medians",medians,read_reference("hallmark_medians.tsv")[,
        .(stage,group,day,replicate,members,rate=F100)],index,exact="members")
write_audit(medians,"hallmark_medians.tsv")
series <- rbindlist(lapply(c("raw","adjusted"),function(st) {
  x <- interaction(medians[stage==st & day %in% c(1L,3L)],"rate")
  x[,stage:=st]
}))
compare("series",series,read_reference("hallmark_series.tsv")[,.(stage,replicate,fold=F100)],
        c("stage","replicate"))
write_audit(series,"hallmark_series.tsv")
interactions <- series[,as.list(summarize_fold(fold)),by=stage]
compare("interaction",interactions,read_reference("hallmark_interaction.tsv")[,
        .(stage,fold=F100,lower=lower_F100,upper=upper_F100,p=p_F100)],"stage")
write_audit(interactions,"hallmark_interaction.tsv")
adipoq <- hallmarks[symbol=="Adipoq"]
stopifnot(nrow(adipoq)==30L)
fractions <- rbindlist(lapply(c("raw","adjusted"),function(stage) {
  x <- fit[[paste0(stage,"_fractions")]][XF==adipoq$XF[1]]
  x[,stage:=stage]
  x[,c(keys,"stage",grep("fraction_highTC",names(x),value=TRUE)),with=FALSE]
}))
adipoq <- merge(adipoq,fractions,by=c(keys,"stage"))
index <- c("stage","sample","XF","day","replicate","symbol","group")
fields <- setdiff(names(adipoq),c(index,"n_raw"))
expected <- f100("adipoq.tsv",index,fields)
compare("adipoq",adipoq[,c(index,fields),with=FALSE],expected,index,exact="n")
write_audit(adipoq,"adipoq.tsv")
if (!fixture) {
  stopifnot(adipoq[stage=="adjusted",sum(ci_lower_kdeg==0)]==11L)
}

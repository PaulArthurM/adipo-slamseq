# Reuse the reviewed F100 membership and preserve overlapping genes in both sets.
prior <- read_reference("hallmark_genes.tsv.gz")
members <- unique(prior[,.(XF,symbol,group)])
stopifnot(!anyDuplicated(members,by=c("XF","group")), !anyDuplicated(members,by=c("symbol","group")),
          nrow(members[symbol=="Adipoq"])==1L)
if (!fixture) stopifnot(nrow(members[group=="Adipogenesis"])==181L,nrow(members[group=="EMT"])==127L)
index <- c("stage","sample","XF","group")
observed <- rbindlist(lapply(stages,function(st) {
  tab <- native[[paste0(st,"_kinetics")]][XF %in% members$XF,.(sample,XF,kdeg)]
  merge(tab,members[,.(XF,group)],by="XF",allow.cartesian=TRUE)[,stage:=st]
}))
hallmark <- join_review("hallmarks",observed,prior[,.(stage,sample,XF,group,kdeg=kdeg_F100)],index)
hallmark <- merge(hallmark,meta[,.(sample,day=day_label[as.character(day)],replicate)],by="sample")
hallmark[,usable:=status=="shared" & is.finite(kdeg_native) & is.finite(kdeg_F100)]
medians <- hallmark[,.(shared=sum(usable),excluded=sum(!usable),
                       native=median(kdeg_native[usable]),F100=median(kdeg_F100[usable])),
                    by=.(stage,group,day,replicate)]
stopifnot(all(medians$shared>0),nrow(medians)==60L)
write_audit(medians,"hallmark_medians.tsv")
trajectory <- medians[,.(native=mean(native),F100=mean(F100),minimum_shared=min(shared),
                         maximum_excluded=max(excluded)),by=.(stage,group,day)]
trajectory[,delta:=native-F100]
write_audit(trajectory,"hallmark_trajectories.tsv")
series <- rbindlist(lapply(stages,function(st) {
  x <- medians[stage==st & day %in% c(1L,3L)]
  a <- interaction(x,"native")
  b <- interaction(x,"F100")
  setnames(a,"fold","native")
  setnames(b,"fold","F100")
  merge(a,b,by="replicate")[,stage:=st]
}))
series[,delta_log2:=log2(native/F100)]
write_audit(series,"hallmark_series.tsv")
summary <- series[,{
  a <- summarize_fold(native)
  b <- summarize_fold(F100)
  .(native=a["fold"],F100=b["fold"],delta_log2=log2(a["fold"]/b["fold"]),
    lower_native=a["lower"],upper_native=a["upper"],lower_F100=b["lower"],upper_F100=b["upper"],
    p_native=a["p"],p_F100=b["p"],direction_changed=sign(a["fold"]-1)!=sign(b["fold"]-1),
    significance_changed=(a["p"]<.05)!=(b["p"]<.05))
},by=stage]
reported <- read_reference("hallmark_interaction.tsv")[,.(stage,reported_F100=F100)]
write_audit(merge(summary,reported,by="stage"),"hallmark_interaction.tsv")

adipoq_id <- members[symbol=="Adipoq",XF]
adipoq <- rbindlist(lapply(stages,function(st) {
  k <- native[[paste0(st,"_kinetics")]][XF==adipoq_id]
  f <- native[[paste0(st,"_fractions")]][XF==adipoq_id]
  fields <- grep("fraction_highTC",names(f),value=TRUE)
  merge(k,f[,c(keys,fields),with=FALSE],by=keys)[,stage:=st]
}))
index <- c(keys,"stage")
fields <- setdiff(names(adipoq),c(index,"n_raw"))
expected <- f100("adipoq.tsv",index,fields)
adipoq <- join_review("adipoq",adipoq[,c(index,fields),with=FALSE],expected,index)
adipoq <- merge(adipoq,meta[,.(sample,day=day_label[as.character(day)],replicate)],by="sample")
adipoq[, `:=`(delta_kdeg=kdeg_native-kdeg_F100,delta_fraction=fraction_highTC_native-fraction_highTC_F100,
             zero_lower_changed=(ci_lower_kdeg_native==0)!=(ci_lower_kdeg_F100==0),
             infinite_upper_changed=is.infinite(ci_upper_thalf_native)!=is.infinite(ci_upper_thalf_F100))]
write_audit(adipoq,"adipoq.tsv")

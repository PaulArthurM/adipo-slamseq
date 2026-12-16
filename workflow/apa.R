source("workflow/common.R")
library(DEXSeq)
args <- commandArgs(TRUE)
# Keep native feature assignments. Resolve only IDs with identical coordinates.
gtf <- fread(cmd=paste("awk -F '\\t' '$3==\"3UTR\"' ",shQuote(args[2])),
             sep="\t",header=FALSE,quote="",select=c(1,4,5,7,9))
attribute <- function(x,key) {
  pattern <- paste0('.*',key,' "([^"]+)".*')
  stopifnot(all(grepl(pattern,x)))
  sub(pattern,"\\1",x)
}
gtf[, XF := attribute(V9,"gene_id")]
gtf[, id := attribute(V9,"utr_id")]
gtf[, region := paste(XF,V1,V4,V5,V7,sep=":")]
map <- unique(gtf[,.(id,region,XF,chrom=V1,start=V4,end=V5,strand=V7)])
stopifnot(!anyDuplicated(map$id))
cb <- fread(cmd=paste("gzip -dc",shQuote(args[1])),select=c("sample","threepUTR","n"))
cb <- cb[,.(n=sum(n)),by=.(sample,threepUTR)]
regions <- setNames(map$region,map$id)
assignments <- unique(cb$threepUTR)
resolved <- vapply(strsplit(assignments,"+",fixed=TRUE),function(ids){
  choices <- unique(unname(regions[ids]))
  if(length(choices)==1L) choices else NA_character_
},character(1))
cb[, region := resolved[match(threepUTR,assignments)]]
write_table(cb[,.(total=sum(n),resolved=sum(n[!is.na(region)])),by=sample],"apa_qc")
features <- unique(map[,!"id",with=FALSE])
tab <- merge(cb[!is.na(region),.(n=sum(n)),by=.(sample,region)],features,by="region")
counts <- count_matrix(tab,"region")
features <- features[match(rownames(counts),region)]
features[, boundary := ifelse(strand=="+",end,start)]
# Pooled coverage filter independent of day; only genes with distinct termini.
features[, supported := rowSums(counts>=cfg$min_feature_reads)>=3]
features[, keep := supported & uniqueN(boundary[supported])>=2 &
           uniqueN(chrom)==1 & uniqueN(strand)==1,by=XF]
write_table(features,"apa_features")
counts <- counts[features$keep,,drop=FALSE]
features <- features[keep==TRUE]
if(nrow(counts)<2) stop("No resolvable terminal-exon usage. Inspect apa_qc and apa_features.")
features[, feature := sprintf("E%07d",.I)]
features[, direction := ifelse(strand=="+",boundary,-boundary)]
features[, distal := direction==max(direction),by=XF]
terms <- coldata[,c("replicate","day")]
full <- ~ sample + exon + replicate:exon + day:exon
reduced <- ~ sample + exon + replicate:exon
d <- DEXSeqDataSet(counts, terms, design=full, featureID=features$feature,groupID=features$XF)
d <- estimateSizeFactors(d)
d <- estimateDispersions(d, quiet=TRUE)
d <- testForDEU(d,fullModel=full,reducedModel=reduced)
res <- DEXSeqResults(d,independentFiltering=FALSE)
features[, usage_FDR := res$padj[match(feature,as.character(res$featureID))]]
stopifnot(any(is.finite(features$usage_FDR)))
totals <- rowsum(counts,features$XF)
usage <- counts/totals[features$XF,,drop=FALSE]
usage[!is.finite(usage)] <- NA_real_
write_table(as.data.table(counts,keep.rownames="region"),"terminal_counts")
write_table(as.data.table(usage,keep.rownames="region"),"terminal_usage")
# Omnibus FDR applies to the entire trajectory. Day effects are descriptive.
out <- rbindlist(lapply(days,function(stage){
  delta <- usage[,meta$day==stage,drop=FALSE]-usage[,meta$day=="d0",drop=FALSE]
  result <- copy(features)
  result[,day := stage]
  result[,pairs := rowSums(is.finite(delta))]
  result[,delta_usage := rowMeans(delta,na.rm=TRUE)]
  result[,candidate := pairs>=2 & usage_FDR<cfg$fdr & abs(delta_usage)>=cfg$min_change &
           apply(usage,1,max,na.rm=TRUE)>=cfg$min_usage]
  result
}))
write_table(out,"apa")

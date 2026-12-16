source("workflow/common.R")
library(DESeq2)
library(limma)

# Total exonic abundance, with block-adjusted omnibus and day vs baseline tests.
tab <- fread("results/counts.tsv")
counts <- as.matrix(tab[, meta$sample, with=FALSE])
rownames(counts) <- tab$XF
dds <- DESeqDataSetFromMatrix(counts[rowSums(counts >= 10) >= 3, ], coldata, design)
dds <- DESeq(dds, quiet=TRUE)
write_table(as.data.table(counts(dds,normalized=TRUE),keep.rownames="XF"),"normalized")
omnibus <- results(nbinomLRT(dds, reduced=~replicate))
write_table(data.table(XF=rownames(dds), p=omnibus$pvalue, FDR=omnibus$padj),"abundance_overall")
abundance <- rbindlist(lapply(days, function(d) {
  res <- results(dds, contrast=c("day",d,"d0"), alpha=cfg$fdr)
  data.table(XF=rownames(dds),day=d,abundance_log2FC=res$log2FoldChange,
             abundance_FDR=res$padj)
}))
write_table(abundance,"abundance")

# Use EZbakR log-rate uncertainty in a blocked, precision-weighted limma fit.
k <- fread("results/kinetics.tsv")
k <- merge(k,meta[,.(sample,day)],by="sample")
k[, usable := n >= cfg$min_reads & is.finite(log_kdeg) & is.finite(se_log_kdeg) &
    se_log_kdeg>0 & is.finite(ci_upper_thalf) & ci_lower_thalf>0]
qc <- k[,.(usable=sum(usable,na.rm=TRUE)),by=.(XF,day)]
write_table(qc,"stability_support")
eligible <- qc[,.(ok=.N==5 && all(usable>=2)),by=XF][ok==TRUE,XF]
k <- k[XF %in% eligible & usable==TRUE]
stopifnot(length(eligible)>1)
wide <- function(field) {
  x <- dcast(k, XF ~ sample, value.var=field)
  mat <- as.matrix(x[,meta$sample,with=FALSE])
  rownames(mat) <- x$XF
  mat/log(2)
}
y <- wide("log_kdeg")
se <- wide("se_log_kdeg")
X <- model.matrix(design,coldata)
# Add residual biological heterogeneity to the measurement variance.
residual_var <- lmFit(y,X)$sigma^2
extra <- pmax(0,residual_var-rowMeans(se^2,na.rm=TRUE))
weights <- 1/(se^2+extra)
weights[!is.finite(weights)] <- 0
fit <- eBayes(lmFit(y,X,weights=weights))
cols <- paste0("day",days)
overall <- topTable(fit,coef=cols,number=Inf,sort.by="none")
write_table(data.table(XF=rownames(overall),p=overall$P.Value,FDR=overall$adj.P.Val),
            "stability_overall")
stability <- rbindlist(lapply(days,function(d) {
  result <- topTable(fit,coef=paste0("day",d),number=Inf,sort.by="none",confint=TRUE)
  data.table(XF=rownames(result),day=d,log2_kdeg_change=result$logFC,
             lower=result$CI.L,upper=result$CI.R,stability_FDR=result$adj.P.Val)
}))
stability[, call := fcase(
  stability_FDR<cfg$fdr & log2_kdeg_change <= -log2(cfg$min_fold),"apparent stabilization",
  stability_FDR<cfg$fdr & log2_kdeg_change >= log2(cfg$min_fold),"apparent destabilization",
  default="inconclusive")]
write_table(stability,"stability")

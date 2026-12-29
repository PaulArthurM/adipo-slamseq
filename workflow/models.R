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
k <- merge(k,meta[,.(sample,day,replicate)],by="sample")
k[, usable := n >= cfg$min_reads & is.finite(log_kdeg) & is.finite(se_log_kdeg) &
    se_log_kdeg>0 & is.finite(ci_upper_thalf) & ci_lower_thalf>0]
qc <- k[,.(usable=sum(usable,na.rm=TRUE)),by=.(XF,day)]
write_table(qc,"stability_support")
eligible <- qc[,.(ok=.N==5 && all(usable>=2)),by=XF][ok==TRUE,XF]
# Pair within biological series. A missing day only removes that pair.
valid <- k[usable==TRUE,.(XF,day,replicate,log_kdeg,se_log_kdeg)]
stopifnot(!anyDuplicated(valid,by=c("XF","day","replicate")))
reference <- valid[, .N, by=XF][N==nrow(meta), XF]
stopifnot(length(reference)>1L)
baseline <- valid[day=="d0",.(XF,replicate,base=log_kdeg,base_se=se_log_kdeg)]
paired <- merge(valid[day!="d0"], baseline, by=c("XF","replicate"))
paired[, n_pairs := .N, by=.(XF,day)]
paired <- paired[n_pairs>=2]
paired[, change := (base-log_kdeg)/log(2)]
paired[, variance := (base_se^2 + se_log_kdeg^2)/log(2)^2]
paired[, is_reference := XF %in% reference]

# The bootstrap describes reference-set sensitivity, not biological replication.
set.seed(42)
shifts <- paired[, {
  ref <- change[is_reference]
  boot <- replicate(1000L, median(sample(ref,length(ref),replace=TRUE)))
  .(reference_genes=length(ref), eligible_pairs=.N, shift=median(ref),
    boot_low=unname(quantile(boot,.025)), boot_high=unname(quantile(boot,.975)),
    broad_shift=median(change))
}, by=.(day,replicate)]
stopifnot(all(shifts$reference_genes==length(reference)), nrow(shifts)==length(days)*3)
write_table(shifts,"reference_shifts")
paired <- merge(paired,shifts[,.(day,replicate,shift,broad_shift)],by=c("day","replicate"))
paired[, relative := change-shift]
paired[, broad := change-broad_shift]
write_table(paired,"paired_changes")

# Intercept-only weighted limma on paired differences. Reference offsets
# are treated as fixed. Fit and adjust each day and measure separately.
fit_day <- function(stage) {
  z <- paired[day==stage]
  z[, replicate := factor(replicate,levels=levels(meta$replicate))]
  matrix_for <- function(field) {
    x <- dcast(z, XF ~ replicate, value.var=field,drop=c(TRUE,FALSE))
    mat <- as.matrix(x[, -1, with=FALSE])
    rownames(mat) <- x$XF
    mat
  }
  v <- matrix_for("variance")
  w <- 1/v
  w[!is.finite(w)] <- 0
  stopifnot(all(rowSums(w>0)>=2),nrow(w)>1)
  fit_measure <- function(field) {
    y <- matrix_for(field)
    fit <- eBayes(lmFit(y,matrix(1,ncol(y),1),weights=w))
    tab <- topTable(fit,coef=1,number=Inf,sort.by="none",confint=TRUE)
    stopifnot(identical(rownames(tab),rownames(w)))
    tab
  }
  raw <- fit_measure("change")
  rel <- fit_measure("relative")
  broad <- fit_measure("broad")
  label <- function(tab,prefix) {
    hit <- is.finite(tab$adj.P.Val) & tab$adj.P.Val < cfg$fdr
    fcase(hit & tab$logFC >= log2(cfg$min_fold),paste(prefix,"stabilization"),
          hit & tab$logFC <= -log2(cfg$min_fold),paste(prefix,"destabilization"),
          default="inconclusive")
  }
  data.table(XF=rownames(w), day=stage, n_pairs=rowSums(w>0),
    log2_kdeg_change=-raw$logFC, lower=-raw$CI.R, upper=-raw$CI.L,
    halflife_log2FC=raw$logFC, stability_FDR=raw$adj.P.Val, call=label(raw,"apparent"),
    relative_halflife_log2FC=rel$logFC, relative_lower=rel$CI.L, relative_upper=rel$CI.R,
    relative_FDR=rel$adj.P.Val, relative_call=label(rel,"relative"),
    broad_log2FC=broad$logFC, broad_FDR=broad$adj.P.Val,
    reference_robust=label(rel,"relative")!="inconclusive" &
                     label(rel,"relative")==label(broad,"relative"))
}
stability <- rbindlist(lapply(days,fit_day))
write_table(stability,"stability")

# Retain the secondary uncentered omnibus test on the complete time course.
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

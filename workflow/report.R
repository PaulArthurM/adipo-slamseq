source("workflow/common.R")
read <- function(name) fread(file.path("results",paste0(name,".tsv")))
ab <- read("abundance")
st <- read("stability")
apa <- read("apa")
rates <- merge(meta,read("mutation_rates"),by="sample")
qc <- merge(merge(rates,read("library_qc"),by="sample"),read("apa_qc"),by="sample")
qc[, resolved_fraction := resolved/total]
qc[, separation_ok := is.finite(pnew) & is.finite(pold) & pnew>pold]
write_table(qc,"diagnostics")

# Preserve gene-only and usage-only findings. Do not count a gene twice in summaries.
joint <- merge(ab,st,by=c("XF","day"),all=TRUE)
joint[, abundance_flag := abundance_FDR<cfg$fdr & abs(abundance_log2FC)>=log2(cfg$min_fold)]
combined <- merge(joint,apa,by=c("XF","day"),all=TRUE,allow.cartesian=TRUE)
write_table(combined,"integrated")
capture.output(sessionInfo(),read("provenance"),sapply(c("DEXSeq","DESeq2","limma"),
              function(x) as.character(packageVersion(x))),file="results/session.txt")
summary <- rbindlist(lapply(days,function(d){
  x <- joint[day==d]
  data.table(Stage=d,Expressed_changes=sum(x$abundance_flag,na.rm=TRUE),
             Tested=nrow(st[day==d]),
             Relative_up=sum(x$relative_call=="relative stabilization",na.rm=TRUE),
             Relative_down=sum(x$relative_call=="relative destabilization",na.rm=TRUE),
             Robust=sum(x$reference_robust,na.rm=TRUE),
             Apparent_up=sum(x$call=="apparent stabilization",na.rm=TRUE),
             Apparent_down=sum(x$call=="apparent destabilization",na.rm=TRUE),
             Usage_candidates=uniqueN(apa[day==d & candidate==TRUE,XF]))
}))
html_table <- function(df) {
  body <- apply(as.data.frame(df),1,function(x) paste0("<tr><td>",paste(x,collapse="</td><td>"),"</td></tr>"))
  paste0("<table><tr><th>",paste(names(df),collapse="</th><th>"),"</th></tr>",
         paste(body,collapse=""),"</table>")
}
svg("results/overview.svg", width=10, height=4)
par(mfrow=c(1,2),mar=c(4,4,3,1))
boxplot(relative_halflife_log2FC~day,data=st,outline=FALSE,col="#96d4c8",
        ylab="Relative log2 half-life change",xlab="Day vs baseline",main="Relative stability")
abline(h=0,lty=2)
boxplot(delta_usage~day,data=apa[distal==TRUE],outline=FALSE,col="#abcbea",
        ylab="Change in relative usage",xlab="Day vs baseline",main="Distal terminal features")
abline(h=0,lty=2)
dev.off()
writeLines(c('<!doctype html><meta charset="utf-8"><title>Adipogenesis | RNA dynamics</title>',
 '<style>body{font:16px/1.5 system-ui;margin:4% auto;max-width:1100px;color:#153346}h2{color:#086e65}td,th{padding:7px;text-align:right;border-bottom:1px solid #dae4eb}th{background:#edf5f6}img{width:100%}</style>',
 '<h1>RNA dynamics during adipogenesis</h1>',
 '<p>15 libraries · three matched series · 45 min pulse · d0 denotes published day −2.</p>',
 '<p>Each comparison uses two or three matched pairs. Relative changes subtract the median log2 half-life change among genes supported in all 15 samples, separately for each pair. A relative decrease can coexist with a longer apparent half-life. Robust counts include relative calls that retain direction and pass both thresholds with the broader reference.</p>',
 '<p>Reference shifts are treated as fixed in limma. Bootstrap intervals below describe sensitivity to resampling reference genes. With only two or three pairs, treat gene-level results as exploratory.</p>',
 '<h2>Genes by stage</h2>',html_table(summary),
 '<p>Abundance and turnover use within-contrast BH adjustment and fold thresholds. Usage candidates combine an omnibus DEXSeq test with descriptive paired differences. A candidate at a stage does not imply a stage-specific significant test.</p>',
 '<img src="overview.svg" alt="Stage distributions of turnover and terminal feature changes">',
 '<h2>Reference shifts in log2 units</h2>',html_table(read("reference_shifts")[,lapply(.SD,function(v) if(is.numeric(v)) round(v,3) else v)]),
 '<p><a href="stability.tsv">Paired estimates</a> · <a href="paired_changes.tsv">Per-pair changes</a></p>',
 '<h2>Interpretation</h2><p>Turnover assumes approximately constant RNA levels during each pulse. Changing transcription and cell division can mimic decay changes. Inspect abundance flags and kinetic intervals. No unlabeled controls were available. Check conversion rates and the separation of estimated background and labeled populations before inference.</p>',
 '<p>Native terminal-exon usage can reflect splicing, overlapping annotations or priming. Distal features are ordered by strand. These results alone cannot establish a specific cleavage site or causal effects on RNA decay.</p>',
 '<h2>Library diagnostics</h2>',html_table(qc[,.(sample,reads,pold=signif(pold,3),pnew=signif(pnew,3),
   conversion=signif(conversion,3),resolved_fraction=round(resolved_fraction,3),separation_ok)]),
 '<p><a href="integrated.tsv">Integrated results</a> · <a href="session.txt">Software versions</a></p>'),
 "results/report.html")

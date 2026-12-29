# Operate exclusively on disposable synthetic reference tables.
library(data.table)
args <- commandArgs(TRUE)
directory <- args[1]
if (args[2]=="prepare") {
  path <- file.path(directory,"stability.tsv.gz")
  previous <- fread(cmd=paste("gzip -dc",shQuote(path)))
  shared <- previous[day==1 & tested_F100==TRUE]
  stopifnot(nrow(shared)>=2L)
  # Simulate a pair of exchanged genes and a significant reversal in the
  # reference only. The saved native fit must remain exactly reproducible.
  previous[day==1 & XF==shared$XF[1],tested_F100:=FALSE]
  extra <- copy(shared[1])
  extra[,XF:="reference_only"]
  previous <- rbind(previous,extra)
  reversal <- previous[day==7 & tested_F100==TRUE & stability_FDR_F100<.05,XF][1]
  stopifnot(!is.na(reversal))
  previous[day==7 & XF==reversal,`:=`(halflife_log2FC_F100=-halflife_log2FC_F100,
                                      call_F100="apparent destabilization")]
  fwrite(previous,path,sep="\t",na="NA")
} else {
  read <- function(name) fread(file.path(directory,name))
  changes <- read("membership_changes.tsv")[table=="stability"]
  stopifnot(nrow(changes)==2L, all(changes$day==1L),setequal(changes$status,c("gained","lost")),
            changes[status=="lost",XF]=="reference_only")
  calls <- read("stability_summary.tsv")[day==1 & measure=="apparent"]
  reversal <- read("stability_summary.tsv")[day==7 & measure=="apparent"]
  stopifnot(calls$gained==1L,calls$lost==1L,reversal$significant_reversals==1L,
            any(read("stability_changes.tsv")$apparent_significant_reversal),
            all(read("repeat_summary.tsv")$different==0L),
            nrow(read("hallmark_trajectories.tsv"))==20L,nrow(read("adipoq.tsv"))==30L)
  cat("Synthetic concordance checks passed\n")
}

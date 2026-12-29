lib <- commandArgs(TRUE)[1]
.libPaths(c(lib,.libPaths()))
stopifnot(packageVersion("MAAPER")=="1.1.1",
          packageVersion("GenomicFeatures")=="1.54.1",
          !requireNamespace("txdbmaker",quietly=TRUE))
gtf <- tempfile(fileext=".gtf")
writeLines('chr1\ttest\texon\t1\t800\t.\t+\t.\tgene_id "g"; transcript_id "t";',gtf)
db <- GenomicFeatures::makeTxDbFromGFF(gtf,"gtf")
stopifnot(length(GenomicFeatures::exonsBy(db,by="gene"))==1)
print(sessionInfo())

# Small synthetic cB for integration testing in a disposable directory.
library(data.table)
set.seed(42)
m <- fread("config/samples.tsv")
genes <- sprintf("G%04d", 1:150)
g <- data.table(gene = rep(genes, each=2), id = paste0("U", 1:300))
gtf <- g[, .(chr="chr1", source="test", type="3UTR", start=1000*.I,
             end=1000*.I+250, score=".", strand="+", phase=".",
             attributes=sprintf('gene_id "%s"; utr_id "%s";', gene, id))]
fwrite(gtf, "test.gtf", sep="\t", col.names=FALSE, quote=FALSE)
mu <- runif(150, 200, 1000)
cb <- rbindlist(lapply(seq_len(nrow(m)), function(i) {
  n <- rnbinom(150, mu=mu, size=20)
  index <- rep(1:150,n)
  day <- m$day[i]
  fn <- ifelse(index < 36 & day==7, .35, .14)
  distal <- rbinom(length(index), 1, ifelse(index < 36 & day==7,.75,.45))
  nT <- sample(9:16,length(index),replace=TRUE)
  TC <- rbinom(length(index), nT, ifelse(runif(length(index)) < fn,.055,.0015))
  dt <- data.table(sample=m$sample[i], XF=genes[index], nT, TC,
                   threepUTR=paste0("U",index*2-1+distal))
  dt[, .(n=.N), by=names(dt)]
}))
fwrite(cb,"example.csv.gz")

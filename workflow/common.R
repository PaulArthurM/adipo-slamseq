.libPaths(c(normalizePath("work/R"), .libPaths()))
library(data.table)
setDTthreads(4)
meta <- fread("config/samples.tsv", select=c("sample","day","replicate","tl"))
meta[, day := factor(paste0("d",pmax(day,0)), levels=c("d0","d1","d3","d5","d7"))]
meta[, replicate := factor(replicate)]
design <- ~ replicate + day
days <- levels(meta$day)[-1]
params <- fread("work/parameters.tsv")
cfg <- as.list(setNames(params$value,params$name))
dir.create("results", showWarnings=FALSE)
write_table <- function(x, name) fwrite(x, file.path("results",paste0(name,".tsv")), sep="\t",na="NA")
count_matrix <- function(dt, key) {
  tab <- dcast(dt, as.formula(paste(key,"~ sample")), value.var="n",fun.aggregate=sum,fill=0)
  mat <- as.matrix(tab[, meta$sample, with=FALSE])
  rownames(mat) <- tab[[key]]
  stopifnot(all(is.finite(mat)), all(mat>=0), all(mat==floor(mat)))
  storage.mode(mat) <- "integer"
  mat
}
coldata <- as.data.frame(meta)
rownames(coldata) <- meta$sample

# Optional reviewed native directory for server acceptance only.
library(data.table)
args <- commandArgs(TRUE)
read_result <- function(name) fread(file.path("results",paste0(name,".tsv")))
samples <- fread("config/samples.tsv")$sample
rates <- read_result("mutation_rates")
dropout <- read_result("dropout")
qc <- read_result("calibration_qc")
provenance <- read_result("provenance")
for (tab in list(rates,dropout,qc,read_result("library_qc"),read_result("kinetic_support"))) {
  stopifnot(!anyDuplicated(tab$sample),setequal(tab$sample,samples))
}
stopifnot(all(rates$pnew>rates$pold),all(dropout$pdo>=0 & dropout$pdo<1),
          provenance[field=="dropout_passes",value]=="1",
          provenance[field=="factr",value]=="1e4",
          provenance[field=="stability_input",value]=="kinetics.tsv",
          provenance[field=="patched_sha256",value]==
            "4c684f5940554e00a8e5bbb06ae2e1c6445555f6935bc1488ab1aa4f65da2d15")
tables <- lapply(c("fractions","fractions_adjusted","kinetics","kinetics_adjusted"),read_result)
keys <- c("sample","XF")
for (x in tables) {
  setorderv(x,keys)
  stopifnot(!anyDuplicated(x,by=keys),!anyNA(x[,..keys]),
            identical(x[,..keys],tables[[1]][,..keys]),all(x$n_raw==tables[[1]]$n))
}
raw <- tables[[1]]
adjusted <- tables[[2]]
pdo <- dropout$pdo[match(raw$sample,dropout$sample)]
stopifnot(isTRUE(all.equal(raw$fraction_highTC/(1-pdo+raw$fraction_highTC*pdo),
                          adjusted$fraction_highTC,tolerance=1e-10)),
          all(tables[[3]]$n==raw$n),all(tables[[4]]$n==adjusted$n))
counts <- melt(read_result("counts"),id.vars="XF",variable.name="sample",value.name="n",
               variable.factor=FALSE)[n>0]
setorderv(counts,keys)
stopifnot(identical(counts[,..keys],raw[,..keys]),all(counts$n==raw$n_raw))
if (length(args)) {
  stopifnot(length(args)==1L)
  previous <- c("raw_fractions","adjusted_fractions","raw_kinetics","adjusted_kinetics")
  for (i in seq_along(previous)) {
    path <- file.path(args[1],paste0(previous[i],".tsv.gz"))
    ref <- fread(cmd=paste("gzip -dc",shQuote(path)))
    setorderv(ref,keys)
    stopifnot(setequal(names(ref),names(tables[[i]])))
    for (field in names(ref)) {
      if (!identical(ref[[field]],tables[[i]][[field]])) stop("Mismatch in ",previous[i]," ",field)
    }
  }
  for (name in c("mutation_rates","dropout")) {
    ref <- fread(file.path(args[1],paste0(name,".tsv")))
    current <- read_result(name)
    setorder(ref,sample)
    setorder(current,sample)
    stopifnot(identical(ref,current))
  }
  omnibus <- read_result("stability_overall")
  stopifnot(nrow(raw)==297153L,nrow(omnibus)==765L,sum(omnibus$FDR<.05,na.rm=TRUE)==734L)
  cat("Accepted native exports reproduced. Five-day genes 765, significant 734.\n")
}
cat("Native output checks passed\n")

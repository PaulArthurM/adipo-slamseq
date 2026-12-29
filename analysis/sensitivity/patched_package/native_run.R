library(data.table)
setDTthreads(1)
args <- commandArgs(TRUE)
out <- args[3]
reference <- args[5]
fixture <- args[6]=="test"
audit_dir <- "analysis/sensitivity/calibration_audit"
source("workflow/native_kinetics.R")
build <- load_verified_ezbakr(args[1],args[2])
fwrite(build,file.path(out,"build.tsv"),sep="\t")
meta <- fread("config/samples.tsv",select=c("sample","day","replicate","tl"))
stopifnot(nrow(meta)==15L,!anyDuplicated(meta$sample),all(meta$tl==.75),
          setequal(meta$sample,as.vector(outer(paste0("DMSO_d",c(0,1,3,5,7)),LETTERS[1:3],paste,sep="_"))))
meta[,day:=factor(paste0("d",pmax(day,0)),levels=c("d0","d1","d3","d5","d7"))]
meta[,replicate:=factor(replicate)]
cb <- read_masked_counts(args[4],out,meta$sample)
fit <- native_kinetics(cb,meta)
rm(cb)
invisible(gc())

source(file.path(audit_dir,"biology.R"))
library(limma)
keys <- c("sample","XF")
read_reference <- function(name) {
  path <- file.path(reference,name)
  if (endsWith(path,".gz")) {
    return(fread(cmd=paste("gzip -dc",shQuote(path)),tmpdir=out))
  }
  fread(path)
}

# Only the F100 columns are reference values. The old production estimates
# in the same tables are deliberately excluded.
f100 <- function(name, index, fields) {
  ref <- read_reference(name)
  cols <- paste0(fields,"_F100")
  stopifnot(all(c(index,cols) %in% names(ref)))
  setnames(ref[,c(index,cols),with=FALSE],cols,fields)
}

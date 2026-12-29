library(data.table)
setDTthreads(1)
base <- "analysis/apa/maaper"
cfg <- yaml::read_yaml(file.path(base,"config.yaml"))
set.seed(cfg$seed)
samples <- unlist(cfg$samples)
labels6 <- sub("DMSO_d","D",samples)
bams <- file.path("work/maaper/bam",paste0(samples,".bam"))
pas_file <- "work/maaper/references/mouse.PAS.mm10.rds"
out <- "results/maaper/d3_vs_d1"
native <- file.path(out,"native")
report <- cfg$report
write_tsv <- function(x,dir,name) {
  # Round-trip binary64 estimates without the native text export's rounding.
  x <- as.data.frame(x)
  for(col in names(x)) {
    if(is.double(x[[col]])) {
      value <- x[[col]]
      x[[col]] <- sprintf("%.17g",value)
      x[[col]][is.na(value)] <- NA_character_
    }
  }
  write.table(x,file.path(dir,paste0(name,".tsv")),sep="\t",quote=FALSE,
              row.names=FALSE,na="NA",qmethod="double")
}
read_tsv <- function(dir,name) fread(file.path(dir,paste0(name,".tsv")),na.strings="NA")
stable <- function(x) sub("\\..*$","",x)

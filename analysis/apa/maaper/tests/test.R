source("analysis/apa/maaper/summarize.R")
source("analysis/apa/maaper/figure2.R")
dir.create(native,recursive=TRUE)
dir.create(dirname(pas_file),recursive=TRUE)
write_tsv(data.table(sample=samples,bam=bams),native,"bam_order")
gtf <- character()
ann <- fits <- list()
for(i in 1:12) {
  name <- paste0("Gene",i)
  id <- sprintf("ENSMUSG%011d",i)
  strand <- if(i%%2==0) "-" else "+"
  origin <- i*2500
  attr <- sprintf('gene_id "%s.1"; gene_name "%s";',id,name)
  record <- function(type,start,end,tx="a") {
    attrs <- if(type=="gene") attr else paste(attr,sprintf('transcript_id "%s%s";',id,tx))
    paste("chr1","test",type,origin+start,origin+end,".",strand,if(type=="CDS") 0 else ".",attrs,sep="\t")
  }
  gtf <- c(gtf,record("gene",1,2000))
  if(i==7) {
    gtf <- c(gtf,record("exon",1,1000),record("CDS",1,500),record("UTR",501,1000),
             record("exon",1100,2000,"b"),record("CDS",1100,1200,"b"),record("UTR",1201,2000,"b"))
  } else {
    gtf <- c(gtf,record("exon",1,2000),record("CDS",if(strand=="+") 1 else 1601,
                                            if(strand=="+") 500 else 2000),
             record("UTR",if(strand=="+") 501 else 1,if(strand=="+") 2000 else 1600))
  }
  pos <- origin + c(850,1400)
  if(i==8) pos <- c(pos,origin+1200)
  if(i==12) pos <- pos[1]
  ids <- paste("chr1",pos,strand,sep=":")
  type <- rep("Single exon",length(pos))
  if(i==9) type[1] <- "Intron"
  ann[[name]] <- data.frame(Chromosome="chr1",Gene.Symbol=name,Ensemble.ID=id,
                            Intron.exon.location=type,Strand=strand,Position=pos,PAS_ID=ids,
                            LOCATION=type)
  mix <- cbind(c(.8,.2),c(.2,.8))
  if(i%%2==0) mix <- mix[2:1,]
  if(i %in% c(4,5)) mix <- mix[,2:1]
  if(i==8) mix <- rbind(mix*.9,c(.1,.1))
  if(i==12) mix <- matrix(1,1,2)
  rownames(mix) <- ids
  frac <- lapply(1:3,function(k) mix)
  counts <- list(c1=rep(200,3),c2=rep(200,3))
  if(i==6) {
    counts$c1[1] <- 0
    frac[[1]][,1] <- NaN
  }
  z <- list(gene=name,npas=length(ids),pas.type=type,alp_alt=mix,fraclist=frac,
            pval=.001,pval.paired=c(0,1e-9,1e-8,1e-7,1e-6,1e-5,.5,.1,Inf,NA,NA,NA)[i],
            nreads=counts)
  if(i==12) z <- list(gene=name,npas=1,pas=ids,pas.type=type,nreads=counts)
  fits[[name]] <- z
}
fits[10] <- list(NULL)
fits[[11]] <- structure("synthetic failed gene",class="try-error")
writeLines(gtf,cfg$gtf)
saveRDS(ann,pas_file)
saveRDS(fits,file.path(native,"result.rds"))
saveRDS(setNames(as.list(1:12),sprintf("ENSMUSG%011d.1",1:12)),file.path(native,"gtf.rds"))
dens <- lapply(1:6,function(i) density(rnorm(1000,180+i,30),from=0,to=600,n=601))
saveRDS(list(c1=dens[1:3],c2=dens[4:6]),file.path(native,"density_train.rds"))
writeLines(rep("1 genes used for training ...",6),file.path(native,"training.log"))
qc <- file.path(out,"qc")
tables <- file.path(out,"tables")
fig <- file.path(out,"figures")
for(path in c(qc,tables,fig)) dir.create(path)
summarize(qc,tables)
g <- read_tsv(tables,"genes")
stopifnot(nrow(g)==10, sum(g$valid)==7, !g[gene_id=="ENSMUSG00000000006",valid],
          all.equal(g[valid==TRUE,fdr],p.adjust(g[valid==TRUE,pval.paired],"BH")),
          g[gene_id=="ENSMUSG00000000007",classification]=="alternative_terminal",
          g[gene_id=="ENSMUSG00000000009",classification]=="intronic")
stopifnot(g[gene_id=="ENSMUSG00000000001",fdr]==0,
          is.na(g[gene_id=="ENSMUSG00000000009",fdr]))
duplicate <- ann[1:2]
duplicate[[2]]$Ensemble.ID <- duplicate[[1]]$Ensemble.ID
mapping <- reference(duplicate,read_gtf(cfg$gtf)$genes,sprintf("ENSMUSG%011d.1",1:12))$map
stopifnot(nrow(mapping[ambiguous==TRUE])==2L,!any(mapping$resolved),
          identical(mapping[native_match==TRUE,native_gene],"Gene1"))
replicates <- read_tsv(tables,"replicate_usage")
stopifnot(identical(replicates[native_gene=="Gene3" & position==8900,sample],samples),
          all(replicates[native_gene=="Gene3" & position==8900,hard_usage]==c(.2,.2,.2,.8,.8,.8)))
t <- read_tsv(tables,"tandem_utr")
stopifnot(nrow(t)==5,all(t[strand=="+",proximal<distal]),all(t[strand=="-",proximal>distal]),
          all(abs(t$delta_distal_usage-c(.6,.6,.6,-.6,-.6))<1e-8))
l <- read_tsv(tables,"selected_loci")
stopifnot(setequal(l$symbol,c("Gene3","Gene4")),nrow(read_tsv(qc,"failed_genes"))==1)
stopifnot(identical(select_loci(read_tsv(tables,"candidates")[5:1],replicates)$symbol,l$symbol))
figure(fig,qc,tables)
stopifnot(setequal(read_tsv(fig,"panel_A")$day,c("D1","D3")))
stopifnot(nrow(read_tsv(fig,"panel_C"))==nrow(t),nrow(read_tsv(fig,"panel_D"))==18,
          all(file.exists(file.path(fig,paste0("Figure2_pilot.",c("pdf","svg","png"))))))
if(nzchar(Sys.getenv("MAAPER_TEST_FIGURE"))) {
  invisible(file.copy(file.path(fig,"Figure2_pilot.png"),Sys.getenv("MAAPER_TEST_FIGURE"),overwrite=TRUE))
}
report$fdr <- 0
summarize(qc,tables)
figure(fig,qc,tables)
stopifnot(!nrow(read_tsv(fig,"panel_D")),!nrow(read_tsv(fig,"panel_F")))
cat("Synthetic reference, paired BH, classification, loci and figure checks passed\n")
if(requireNamespace("MAAPER",quietly=TRUE)) {
  # One singly annotated training gene and one two-site gene on opposite strands.
  test_ann <- ann[c(3,12)]
  test_ann[[2]]$Position <- 30000+850
  test_ann[[2]]$PAS_ID <- "chr1:30850:-"
  MAAPER::maaper(gtf=cfg$gtf,pas_annotation=test_ann,output_dir="smoke",
                 bam_c1=bams[1:3],bam_c2=bams[4:6],read_len=50,ncores=1,
                 num_pas_thre=25,frac_pas_thre=.05,dist_thre=600,num_thre=50,
                 run="all",subset=NULL,region="all",gtf_rds=NULL,verbose=FALSE,paired=TRUE,bed=FALSE)
  smoke <- readRDS("smoke/result.rds")
  stopifnot(length(smoke)==2,smoke$Gene3$npas==2,smoke$Gene12$npas==1)
  extract_fit(smoke$Gene3,reference(test_ann,read_gtf(cfg$gtf)$genes,
                                   names(readRDS("smoke/gtf.rds")))$pas[native_gene=="Gene3"])
  cat("Installed MAAPER integration passed\n")
} else cat("MAAPER unavailable, skipped installed-package integration\n")


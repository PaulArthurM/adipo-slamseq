source("analysis/apa/maaper/common.R")
options(digits=17)
terminal_types <- c("3' most exon","Single exon")

# GENCODE records are 1-based inclusive. Use the terminal exon of each
# transcript, intersecting generic UTR records with the region after CDS.
read_gtf <- function(path) {
  cmd <- sprintf("awk -F '\\t' '$3~/^(gene|exon|CDS|UTR|three_prime_utr)$/' %s", shQuote(path))
  x <- fread(cmd=cmd,sep="\t",header=FALSE,quote="",select=c(1,3,4,5,7,9),
             col.names=c("chrom","type","start","end","strand","attr"))
  attr_value <- function(a,k) sub(paste0('.*',k,' "([^"]+)".*'),"\\1",a)
  x[, versioned_id := attr_value(attr,"gene_id")]
  genes <- x[type=="gene",.(versioned_id,gene_id=stable(versioned_id),
                           symbol=attr_value(attr,"gene_name"),chrom,strand)]
  x <- x[type!="gene"]
  x[, transcript := attr_value(attr,"transcript_id")]
  x[,attr:=NULL]
  keys <- c("versioned_id","transcript","chrom","strand")
  exons <- x[type=="exon"]
  exons[, extreme := if (strand[1]=="+") max(end) else min(start), by=keys]
  terminal <- exons[(strand=="+" & end==extreme) | (strand=="-" & start==extreme),
                    .(versioned_id,transcript,chrom,strand,exon_start=start,exon_end=end)]
  cds <- x[type=="CDS",.(cds_start=min(start),cds_end=max(end)),by=keys]
  utr <- merge(x[type %chin% c("UTR","three_prime_utr")],cds,by=keys,all.x=TRUE)
  utr <- utr[type=="three_prime_utr" | (strand=="+" & start>cds_end) |
               (strand=="-" & end<cds_start)]
  terminal <- merge(terminal,utr[,.(versioned_id,transcript,chrom,strand,
                                   utr_start=start,utr_end=end)],by=keys,all.x=TRUE,allow.cartesian=TRUE)
  terminal[utr_start<exon_start | utr_end>exon_end, c("utr_start","utr_end"):=list(NA_integer_,NA_integer_)]
  list(genes=genes,terminal=unique(terminal))
}

reference <- function(annotation,genes,model_ids) {
  p <- rbindlist(annotation,idcol="native_gene")
  p <- p[,.(native_gene,gene_id=stable(Ensemble.ID),chrom=Chromosome,strand=Strand,
            pas_id=PAS_ID,position=Position,site_type=Intron.exon.location)]
  stopifnot(all(p$pas_id==paste(p$chrom,p$position,p$strand,sep=":")),
            !anyDuplicated(p,by=c("native_gene","pas_id")))
  groups <- p[,.(gene_id=gene_id[1],id_count=uniqueN(gene_id),chrom_count=uniqueN(chrom),
                 strand_count=uniqueN(strand),pas_chrom=chrom[1],pas_strand=strand[1],
                 n_reference_pas=.N),by=native_gene]
  groups[, repeated := duplicated(gene_id) | duplicated(gene_id,fromLast=TRUE)]
  genes[, repeated_gtf := duplicated(gene_id) | duplicated(gene_id,fromLast=TRUE)]
  mapping <- merge(groups,genes,by="gene_id",all=TRUE,allow.cartesian=TRUE)
  mapping[, matched := !is.na(native_gene) & !is.na(versioned_id)]
  mapping[, ambiguous := matched & (repeated | repeated_gtf | id_count!=1L |
                                       strand_count!=1L | chrom_count!=1L)]
  mapping[, incompatible := matched & (chrom!=pas_chrom | strand!=pas_strand)]
  mapping[, model := versioned_id %chin% model_ids]
  native_names <- groups$native_gene[match(stable(model_ids),groups$gene_id,nomatch=0L)]
  mapping[, native_match := native_gene %chin% native_names]
  mapping[, resolved := matched & model & native_match & !ambiguous & !incompatible]
  list(map=mapping,pas=p,groups=groups)
}

training <- function(densities,log_lines) {
  stopifnot(identical(names(densities),c("c1","c2")),all(lengths(densities)==3L))
  counts <- grep("^[0-9]+ genes used for training",log_lines,value=TRUE)
  n <- if(length(counts)==6L) as.integer(sub(" .*","",counts)) else rep(NA_integer_,6)
  curves <- rbindlist(lapply(1:6,function(i) {
    d <- densities[[(i-1)%/%3+1]][[(i-1)%%3+1]]
    stopifnot(length(d$x)==cfg$fit$dist_thre+1,all(is.finite(d$x)),all(is.finite(d$y)),
              all(d$y>=0),diff(range(d$y))>0,all(diff(d$x)>0))
    data.table(sample=samples[i],distance=d$x,density=d$y)
  }))
  stats <- curves[,{
    peaks <- which(diff(sign(diff(c(-Inf,density,-Inf))))<0)
    list(mode_nt=distance[which.max(density)],local_maxima=length(peaks),
         peak_locations=paste(distance[peaks],collapse=","),
         substantial_peaks=sum(density[peaks]>=0.1*max(density)))
  },by=sample]
  stats[,training_genes:=n]
  stats[,mode_offset_from_median:=mode_nt-median(mode_nt)]
  list(curves=curves,stats=stats)
}

check_usage <- function(x) {
  stopifnot(all(is.finite(x)),all(x>=-1e-8),all(x<=1+1e-8),all(abs(colSums(x)-1)<1e-7))
}

extract_fit <- function(z,sites) {
  ids <- if(z$npas==1L) z$pas else rownames(z$alp_alt)
  stopifnot(length(ids)==z$npas,!anyDuplicated(ids),all(ids %chin% sites$pas_id))
  s <- sites[match(ids,pas_id)]
  stopifnot(identical(as.character(z$pas.type),s$site_type))
  counts <- as.numeric(unlist(z$nreads[c("c1","c2")]))
  stopifnot(length(counts)==6L,all(is.finite(counts)),all(counts>=0))
  mix <- if(z$npas==1L) matrix(1,1,2) else z$alp_alt
  stopifnot(identical(dim(mix),c(length(ids),2L)))
  check_usage(mix)
  s[, ':='(mixture_D1=mix[,1],mixture_D3=mix[,2])]
  fractions <- matrix(NA_real_,length(ids),6L)
  if(z$npas>1L) {
    stopifnot(length(z$fraclist)==3L)
    for(i in 1:3) {
      mat <- z$fraclist[[i]]
      stopifnot(identical(dim(mat),dim(mix)),identical(rownames(mat),ids))
      fractions[,c(i,i+3L)] <- mat
    }
    check_usage(fractions[,counts>0,drop=FALSE])
    stopifnot(all(is.na(fractions[,counts==0,drop=FALSE])))
  }
  pairs <- sum(counts[1:3]>0 & counts[4:6]>0)
  field <- function(x) if(length(x)) as.numeric(x) else NA_real_
  red <- z$diff2
  genes <- data.table(native_gene=z$gene,npas=z$npas,pairs=pairs,
                      pval=field(z$pval),pval.paired=field(z$pval.paired),
                      RLDu=field(z$RLD.utr),RLDi=field(z$RLD.all),
                      REDu=field(red$REDu$RED),REDi=field(red$REDi$RED),
                      REDu.pval=field(red$REDu$pval),REDi.pval=field(red$REDi$pval),
                      REDu_sites=paste(red$REDu$top2,collapse=","),
                      REDi_sites=paste(red$REDi$top2,collapse=","))
  rep <- s[rep(seq_len(.N),6L),.(native_gene,gene_id,chrom,strand,pas_id,position)]
  rep[, ':='(sample=rep(samples,each=length(ids)),hard_usage=as.vector(fractions),
             assigned_reads=if(z$npas==1L) NA_real_ else rep(counts,each=length(ids)),
             native_nreads=rep(counts,each=length(ids)))]
  list(genes=genes,pas=s,rep=rep)
}

adjust <- function(genes) {
  genes[, valid := npas>1 & pairs==3L & is.finite(pval.paired) & pval.paired>=0 & pval.paired<=1]
  genes[, fdr:=NA_real_]
  genes[valid==TRUE,fdr:=p.adjust(pval.paired,method="BH")]
  genes
}

classify <- function(genes,sites,terminal) {
  genes[,classification:=fcase(npas==1,"single",npas>2,"multi",default="unresolved")]
  genes[, ':='(proximal=NA_integer_,distal=NA_integer_,distal_usage_D1=NA_real_,
               distal_usage_D3=NA_real_,transcripts=NA_character_,exon_start=NA_integer_,
               exon_end=NA_integer_,utr_start=NA_integer_,utr_end=NA_integer_)]
  setkey(terminal,versioned_id)
  setkey(sites,native_gene)
  for(i in which(genes$npas==2L & genes$resolved)) {
    s <- sites[.(genes$native_gene[i])]
    if(any(s$site_type=="Intron")) {
      genes$classification[i] <- "intronic"
      next
    }
    if(!all(s$site_type %chin% terminal_types) || uniqueN(s$position)!=2L) next
    s <- s[order(if(strand[1]=="+") position else -position)]
    a <- min(s$position)
    b <- max(s$position)
    t <- terminal[.(genes$versioned_id[i]),nomatch=0L]
    t <- t[chrom==s$chrom[1] & strand==s$strand[1]]
    both <- t[exon_start<=a & exon_end>=b]
    support <- both[utr_start<=a & utr_end>=b]
    if(!nrow(support)) {
      if(!nrow(both) && any(t$exon_start<=a & t$exon_end>=a) &&
         any(t$exon_start<=b & t$exon_end>=b)) genes$classification[i] <- "alternative_terminal"
      next
    }
    setorder(support,transcript,exon_start,utr_start)
    genes[i, ':='(classification="tandem",proximal=s$position[1],distal=s$position[2],
                  distal_usage_D1=s$mixture_D1[2],distal_usage_D3=s$mixture_D3[2],
                  transcripts=paste(unique(support$transcript),collapse=","),
                  exon_start=support$exon_start[1],exon_end=support$exon_end[1],
                  utr_start=support$utr_start[1],utr_end=support$utr_end[1])]
  }
  genes[,delta_distal_usage:=distal_usage_D3-distal_usage_D1]
  genes
}

ranked <- function(x) x[order(fdr,-abs(delta_distal_usage),gene_id)]

select_loci <- function(candidates,replicates) {
  clean <- candidates[complete & !flagged & abs(distal-proximal)>=report$min_spacing]
  use <- merge(clean[,.(native_gene,distal,delta_distal_usage)],replicates,by="native_gene")
  use <- use[position==distal]
  support <- use[,{
    v <- hard_usage[match(samples,sample)]
    list(eligible=.N==6L && all(assigned_reads>=report$min_assigned) &&
           all((v[4:6]-v[1:3])*delta_distal_usage[1]>0))
  },by=native_gene]
  ranked(clean[native_gene %chin% support[eligible==TRUE,native_gene]])[,head(.SD,1),by=direction]
}

bam_summary <- function(qc) {
  metadata <- lapply(sub("\\.bam$",".json",bams),jsonlite::fromJSON)
  sizes <- metadata[[1]]$sizes
  stopifnot(all(vapply(metadata,function(m) identical(m$sizes,sizes),logical(1))))
  stats <- rbindlist(lapply(metadata,function(m) {
    m$sizes <- NULL
    for(key in c("length","mapq","nh")) {
      counts <- unlist(m[[key]])
      m[[key]] <- paste(names(counts),counts,sep=":",collapse=",")
    }
    as.data.table(m)
  }))
  stats[,sample:=samples]
  write_tsv(stats,qc,"bam_qc")
  sizes
}

summarize <- function(qc,tables) {
  order <- read_tsv(native,"bam_order")
  stopifnot(identical(order$sample,samples),identical(order$bam,bams))
  sizes <- bam_summary(qc)
  gtf <- read_gtf(cfg$gtf)
  ann <- readRDS(pas_file)
  # Register the CompressedGRangesList names method before reading the native model.
  loadNamespace("GenomicRanges")
  ref <- reference(ann,gtf$genes,names(readRDS(file.path(native,"gtf.rds"))))
  map <- ref$map
  map[, missing_bam_chrom:=(!is.na(chrom) & !chrom %chin% names(sizes)) |
                            (!is.na(pas_chrom) & !pas_chrom %chin% names(sizes))]
  stopifnot(all(ref$pas$chrom %chin% names(sizes)),
            all(ref$pas$position>=1 & ref$pas$position<=unlist(sizes)[ref$pas$chrom]),
            !any(map$model & map$missing_bam_chrom))
  write_tsv(map,qc,"reference_mapping")
  write_tsv(ref$pas[native_gene %chin% ref$groups[id_count>1L,native_gene]],qc,"mixed_identifiers")
  counts <- c(gencode_genes=nrow(gtf$genes),pas_groups=length(ann),
              pas_ensembl_ids=uniqueN(ref$pas$gene_id),pas_sites=nrow(ref$pas),
              matched_ids=uniqueN(map[matched==TRUE,gene_id]),
              unmatched_gtf=sum(is.na(map$native_gene)),unmatched_pas=sum(is.na(map$versioned_id)),
              ambiguous_ids=uniqueN(map[ambiguous==TRUE,gene_id]),
              chromosome_conflicts=sum(map$matched & map$chrom!=map$pas_chrom),
              strand_conflicts=sum(map$matched & map$strand!=map$pas_strand),
              missing_bam_chrom=sum(map$missing_bam_chrom),resolved=uniqueN(map[resolved==TRUE,gene_id]))
  write_tsv(data.table(metric=names(counts),value=counts),qc,"reference_qc")
  log <- readLines(file.path(native,"training.log"),warn=FALSE)
  train <- training(readRDS(file.path(native,"density_train.rds")),log)
  write_tsv(train$curves,qc,"training_density")
  write_tsv(train$stats,qc,"training_summary")

  result <- readRDS(file.path(native,"result.rds"))
  stopifnot(identical(names(result),names(ann)))
  failed <- vapply(result,inherits,logical(1),"try-error")
  null <- vapply(result,is.null,logical(1))
  errors <- data.table(native_gene=names(result)[failed],
                       message=vapply(result[failed],function(x) gsub("[\\r\\n\\t]+"," ",as.character(x),perl=TRUE),character(1)))
  write_tsv(merge(errors,ref$groups[,.(native_gene,gene_id)],by="native_gene"),qc,"failed_genes")
  setkey(ref$pas,native_gene)
  fits <- lapply(result[!failed & !null],function(z) extract_fit(z,ref$pas[.(z$gene)]))
  stopifnot(length(fits)>0)
  combine <- function(key) rbindlist(lapply(fits,`[[`,key))
  genes <- adjust(combine("genes"))
  sites <- combine("pas")
  replicates <- combine("rep")
  stopifnot(!anyDuplicated(genes$native_gene),!anyDuplicated(sites,by=c("native_gene","pas_id")),
            nrow(replicates)==6L*nrow(sites),sum(genes$npas)==nrow(sites))
  metadata <- map[!is.na(native_gene),.(native_gene,gene_id,versioned_id,symbol,chrom,strand,resolved,native_match)]
  metadata <- metadata[order(!native_match,versioned_id),.SD[1],by=native_gene]
  genes <- merge(genes,metadata,by="native_gene")
  stopifnot(nrow(genes)==length(fits),all(genes$native_match))
  genes <- classify(genes,sites,gtf$terminal)
  for(name in c("sites","replicates")) {
    x <- get(name)
    x <- merge(x,metadata[,.(native_gene,versioned_id,symbol)],by="native_gene")
    if(name=="sites") sites <- x else replicates <- x
  }
  genes[, has_intronic_pas:=native_gene %chin% sites[site_type=="Intron",native_gene]]
  genes[, more_than_two:=npas>2L]
  write_tsv(genes,tables,"genes")
  write_tsv(sites,tables,"pas")
  write_tsv(replicates,tables,"replicate_usage")
  sequence_step <- function(action) {
    status <- system2(Sys.getenv("MAAPER_PYTHON","python"),
                      shQuote(c(file.path(base,"sequence_qc.py"),action,cfg$fasta,qc,tables,bams)))
    stopifnot(status==0)
  }
  sequence_step("sequence")
  audit <- read_tsv(qc,"internal_priming")
  stopifnot(nrow(audit)==nrow(sites))
  audit[,native_gene:=sites$native_gene]
  stopifnot(identical(audit$pas_id,sites$pas_id),identical(audit$gene_id,sites$gene_id))
  write_tsv(audit,qc,"internal_priming")
  flags <- audit[,.(complete=all(!is.na(flagged)),flagged=any(flagged,na.rm=TRUE)),by=native_gene]
  tandem <- merge(genes[valid & classification=="tandem"],flags,by="native_gene")
  tandem[, ':='(significant=fdr<report$fdr,
                candidate=fdr<report$fdr & abs(delta_distal_usage)>=report$effect,
                direction=ifelse(delta_distal_usage>0,"Lengthening","Shortening"))]
  candidates <- ranked(tandem[candidate==TRUE])
  selected <- select_loci(candidates,replicates)
  write_tsv(tandem,tables,"tandem_utr")
  write_tsv(candidates,tables,"candidates")
  write_tsv(selected,tables,"selected_loci")
  sequence_step("tracks")
  stages <- c("Matched reference","Successful fit","Multiple PASs","Valid paired test",
              "Two-site tandem 3′ UTR","FDR < 0.01","|Δ usage| ≥ 0.10","Complete, unflagged")
  # The reference stage includes every native matched name, including ambiguous mappings.
  matched <- unique(map[native_match==TRUE,native_gene])
  stopifnot(all(genes$native_gene %chin% matched))
  sets <- list(matched,genes$native_gene,genes[npas>1,native_gene],genes[valid==TRUE,native_gene],
               tandem$native_gene,tandem[significant==TRUE,native_gene],candidates$native_gene,
               candidates[complete & !flagged,native_gene])
  for(i in 2:8) stopifnot(all(sets[[i]] %chin% sets[[i-1]]))
  stages[6:7] <- c(sprintf("FDR < %g",report$fdr),sprintf("|Δ usage| ≥ %.2f",report$effect))
  write_tsv(data.table(stage=stages,n=lengths(sets)),qc,"filtering_summary")
  fit <- c(submitted=length(result),matched=length(matched),successful=nrow(genes),
           null=sum(null),null_matched=sum(null & names(result) %chin% matched),try_error=sum(failed),
           single=sum(genes$npas==1),multi=sum(genes$npas>1),valid_paired=sum(genes$valid),
           BH_hypotheses=sum(genes$valid),tandem=nrow(tandem),candidates=nrow(candidates),
           flagged=sum(candidates$flagged),unflagged=sum(!candidates$flagged),
           incomplete=sum(!candidates$complete),clean=length(sets[[8]]))
  write_tsv(data.table(metric=names(fit),value=fit),qc,"fit_summary")
  write_tsv(genes[,.(n=.N,valid_paired=sum(valid)),by=classification],qc,"classifications")
  writeLines(c("# D3 versus D1 MAAPER pilot","",
               "DMSO, three matched experiments assumed from A/B/C. Total forward RNA reads.",
               "",paste0("- ",names(counts),": ",counts),"",paste0("- ",names(fit),": ",fit),
               "", "## Training", "",
               sprintf("- %s: mode %.0f nt, offset from median %+.1f nt, %d local maxima ≥10%% of peak, %s training genes.",
                       train$stats$sample,train$stats$mode_nt,train$stats$mode_offset_from_median,
                       train$stats$substantial_peaks,train$stats$training_genes),
               "", "Peak counts describe the native density grid. Inspect separated peaks and outlying modes in panel A.",
               "The published ~190 nt peak is a diagnostic reference. No mode filter was applied.",
               "", "## Candidate counts", "",
               sprintf("- Lengthening: %d",sum(candidates$direction=="Lengthening")),
               sprintf("- Shortening: %d",sum(candidates$direction=="Shortening")),
               "", "Unflagged includes incomplete sequence. Clean requires complete sequence at both sites.",
               "Multi-site paired tests can use only the two most abundant sites. See classifications.tsv and failed_genes.tsv."),
             file.path(qc,"summary.md"))
  capture.output(sessionInfo(),file=file.path(qc,"session.txt"))
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  summarize(args[1],args[2])
}

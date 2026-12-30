source("analysis/apa/maaper/common.R")
directory <- file.path(out,"exploratory")
windows <- c(100L,200L,300L,500L)

orient <- function(coverage,events,sizes) {
  stopifnot(!anyDuplicated(coverage,by=c("gene_id","sample","position")),
            !anyDuplicated(events$gene_id),all(coverage$gene_id %in% events$gene_id),
            all(coverage$sample %in% samples),all(is.finite(coverage$cpm) & coverage$cpm>=0),
            all(coverage$position==as.integer(coverage$position)),
            all(coverage$retained_mapped==sizes$unique_primary[match(coverage$sample,sizes$sample)]))
  if("read_starts" %in% names(coverage))
    stopifnot(all(coverage$read_starts>=0 & coverage$read_starts==as.integer(coverage$read_starts)))
  x <- merge(coverage,events[,.(gene_id,chrom,strand,proximal,distal)],by=c("gene_id","chrom","strand"))
  stopifnot(nrow(x)==nrow(coverage),all(x$strand %in% c("+","-")))
  x[,orientation:=ifelse(strand=="+",1L,-1L)]
  x[, ':='(offset=(position-proximal)*orientation,gap=(distal-proximal)*orientation)]
  stopifnot(all(x$gap>0))
  x
}

# The reviewed 300 nt calculation includes the PAS at offset zero.
integrate <- function(x,width,field) {
  if(!nrow(x)) return(data.table(gene_id=character(),sample=character(),complete=logical(),
                                 proximal_sum=numeric(),distal_sum=numeric()))
  x[,{
    proximal <- offset>=1L-width & offset<=0L
    distal <- offset>=gap-width+1L & offset<=gap
    complete <- sum(proximal)==width && sum(distal)==width
    values <- get(field)
    list(complete=complete,proximal_sum=if(complete) sum(values[proximal]) else NA_real_,
         distal_sum=if(complete) sum(values[distal]) else NA_real_)
  },by=.(gene_id,sample)]
}

measure <- function(x,events,reps,field) {
  design <- events[,.(gene_id,symbol,direction,delta_distal_usage,transcripts,separation_nt,
                      exon_available=ifelse(strand=="+",proximal-exon_start+1L,exon_end-proximal+1L))]
  stopifnot(all(events$selected),all(events$classification=="tandem"),
            all(events$exon_start<=pmin(events$proximal,events$distal)),
            all(events$exon_end>=pmax(events$proximal,events$distal)),
            all(!is.na(events$transcripts)),all(nzchar(events$transcripts)),
            all(events$separation_nt==abs(events$proximal-events$distal)))
  design <- merge(design,CJ(gene_id=design$gene_id,sample=samples),by="gene_id")
  result <- rbindlist(lapply(windows,function(w) {
    eligible <- unique(design[separation_nt>=w & exon_available>=w,gene_id])
    sums <- integrate(x[gene_id %in% eligible],w,field)
    rows <- merge(design,sums,by=c("gene_id","sample"),all.x=TRUE)
    rows[,status:=fcase(separation_nt<w,"overlap",exon_available<w,"outside_terminal_exon",
                        is.na(complete),"coverage_unavailable",!complete,"incomplete_window",
                        proximal_sum+distal_sum==0,"zero_signal",default="ok")]
    rows[, ':='(window_nt=w,metric=field,distal_fraction=NA_real_)]
    rows[status=="ok",distal_fraction:=distal_sum/(proximal_sum+distal_sum)]
    rows
  }))
  result <- merge(result,reps[,.(gene_id,sample,hard_usage)],by=c("gene_id","sample"))
  stopifnot(nrow(result)==nrow(events)*6L*length(windows))
  result[, ':='(replicate=substring(sample,9),day=substring(sample,6,7))]
  setorder(result,window_nt,gene_id,replicate,day)
  pairs <- result[,.(D1=distal_fraction[1],D3=distal_fraction[2],
                     delta_pp=100*diff(distal_fraction),hard_delta_pp=100*diff(hard_usage),
                     mixture_delta_pp=100*delta_distal_usage[1]),
                  by=.(metric,window_nt,gene_id,symbol,direction,replicate)]
  pairs[, ':='(agrees_hard=delta_pp*hard_delta_pp>0,agrees_mixture=delta_pp*mixture_delta_pp>0)]
  genes <- pairs[,.(mean_delta_pp=if(all(is.finite(delta_pp))) mean(delta_pp) else NA_real_,
                    mixture_delta_pp=mixture_delta_pp[1],
                    all_pairs_agree=if(anyNA(agrees_hard)) NA else all(agrees_hard)),
                 by=.(metric,window_nt,gene_id,symbol,direction)]
  genes[,difference_pp:=mean_delta_pp-mixture_delta_pp]
  genes[,all_windows:=all(is.finite(mean_delta_pp)),by=gene_id]
  genes[,window_range_pp:=if(all(all_windows)) diff(range(mean_delta_pp)) else NA_real_,by=gene_id]
  eligibility <- unique(result[,.(gene_id,window_nt,separation_nt,exon_available)])
  summary <- genes[,{
    ok <- is.finite(mean_delta_pp)
    common <- ok & all_windows
    list(eligible=eligibility[window_nt==.BY$window_nt & separation_nt>=window_nt &
                              exon_available>=window_nt,.N],
         measured=sum(ok),direction_agrees=sum(mean_delta_pp[ok]*mixture_delta_pp[ok]>0),
         all_pairs_agree=sum(all_pairs_agree[ok]),median_abs_difference_pp=median(abs(difference_pp[ok])),
         common_genes=sum(common),common_median_abs_difference_pp=median(abs(difference_pp[common])),
         common_median_range_pp=median(window_range_pp[common]))
  },by=.(metric,window_nt)]
  list(libraries=result,pairs=pairs,genes=genes,summary=summary)
}

diagnostics <- function(dir=directory) {
  events <- read_tsv(dir,"exploratory_events")
  reps <- read_tsv(dir,"exploratory_replicate_usage")
  sizes <- read_tsv(file.path(out,"qc"),"bam_qc")
  full <- file.exists(file.path(dir,"diagnostic_coverage.tsv"))
  cov <- read_tsv(dir,if(full) "diagnostic_coverage" else "coverage")
  if(full) stopifnot(setequal(cov$gene_id,events$gene_id),"read_starts" %in% names(cov))
  x <- orient(cov,events,sizes)
  measures <- lapply(intersect(c("cpm","read_starts"),names(x)),function(field) measure(x,events,reps,field))
  for(name in names(measures[[1]])) {
    table <- rbindlist(lapply(measures,`[[`,name))
    write_tsv(table,dir,paste0("diagnostic_",name))
    if(name=="summary") print(table)
  }
}

if(sys.nframe()==0L) diagnostics()

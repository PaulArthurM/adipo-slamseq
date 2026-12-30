source("analysis/apa/maaper/figure2.R")
options(digits=17)
destination <- file.path(out,"exploratory")
examples <- data.table(symbol=c("Desi1","Cdk16"),
                       gene_id=c("ENSMUSG00000022472","ENSMUSG00000031065"),
                       chrom=c("chr15","chrX"),strand=c("-","+"),
                       proximal=c(81994000L,20698886L),distal=c(81992523L,20699880L),
                       direction=c("Lengthening","Shortening"))

select_events <- function(tandem,usage,sites,priming) {
  x <- copy(tandem)
  keys <- c("native_gene","gene_id","chrom","strand")
  stopifnot(!anyDuplicated(x$gene_id),all(x$valid & x$classification=="tandem" & x$npas==2),
            all(x$strand %in% c("+","-")),
            all((x$distal-x$proximal)*ifelse(x$strand=="+",1,-1)>0),
            all(abs(x$delta_distal_usage-(x$distal_usage_D3-x$distal_usage_D1))<1e-14))
  x[,direction:=ifelse(delta_distal_usage>0,"Lengthening",ifelse(delta_distal_usage<0,"Shortening","Zero"))]
  pas <- merge(x[,c(keys,"proximal","distal"),with=FALSE],sites,by=keys)
  stopifnot(nrow(pas)==2*nrow(x),!anyDuplicated(pas,by=c("gene_id","position")),
            all(pas$position==pas$proximal | pas$position==pas$distal),
            all(pas$pas_id==paste(pas$chrom,pas$position,pas$strand,sep=":")))
  distal <- pas[position==distal][match(x$gene_id,gene_id)]
  stopifnot(nrow(distal)==nrow(x),all(distal$mixture_D1==x$distal_usage_D1),
            all(distal$mixture_D3==x$distal_usage_D3))
  qc <- merge(pas,priming,by=c(keys,"pas_id","position"),all.x=TRUE)
  stopifnot(nrow(qc)==nrow(pas))
  flags <- qc[,.(pass_priming=all(!is.na(flagged) & !flagged) &
                   !anyNA(A_count) & !anyNA(A_fraction) & !anyNA(longest_A) & !anyNA(motif)),
              by=gene_id]
  x[flags,on="gene_id",pass_priming:=i.pass_priming]

  # The count is a gene-library total repeated on both PAS rows.
  u <- merge(distal[,c(keys,"pas_id","position"),with=FALSE],usage,by=c(keys,"pas_id","position"))
  stopifnot(!anyDuplicated(u,by=c("gene_id","sample")),all(u$sample %in% samples))
  u[,library:=labels6[match(sample,samples)]]
  grid <- CJ(gene_id=x$gene_id,sample=samples)
  u <- u[grid,on=.(gene_id,sample)]
  support <- u[,{
    v <- hard_usage[match(samples,sample)]
    change <- v[4:6]-v[1:3]
    list(delta_A=change[1],delta_B=change[2],delta_C=change[3],
         min_reads=min(assigned_reads),pass_reads=isTRUE(all(assigned_reads>=50)))
  },by=gene_id]
  x <- merge(x,support,by="gene_id")
  x[, separation_nt:=abs(distal-proximal)]
  x[, ':='(pass_effect=abs(delta_distal_usage)>=.10,
           pass_direction=(!is.na(delta_A+delta_B+delta_C) &
             delta_A*delta_distal_usage>0 & delta_B*delta_distal_usage>0 & delta_C*delta_distal_usage>0),
           pass_spacing=separation_nt>=200)]
  x[,after_direction:=pass_effect & pass_direction]
  x[,after_priming:=after_direction & pass_priming]
  x[,selected:=after_priming & pass_spacing & pass_reads]
  counts <- rbindlist(lapply(c("pass_effect","after_direction","after_priming","selected"),function(k) {
    keep <- x[[k]]
    data.table(lengthening=sum(keep & x$direction=="Lengthening"),
               shortening=sum(keep & x$direction=="Shortening"),total=sum(keep))
  }))
  counts[,stage:=c("Absolute change ≥ 10 pp","Consistent across three pairs",
                   "Complete, unflagged QC","Spacing and read support")]
  events <- x[selected==TRUE][order(direction,delta_distal_usage,gene_id)]
  reps <- merge(events[,.(gene_id,direction,delta_distal_usage)],u,by="gene_id")
  setorder(reps,direction,delta_distal_usage,gene_id,library)
  list(audit=x,events=events,counts=counts,reps=reps)
}

prepare <- function(root=out,dir=destination) {
  tables <- file.path(root,"tables")
  qc <- file.path(root,"qc")
  read <- function(name,folder=tables) {
    path <- file.path(folder,paste0(name,".tsv"))
    if(!file.exists(path)) stop("Missing required pilot export: ",path)
    read_tsv(folder,name)
  }
  g <- read("genes")
  t <- read("tandem_utr")
  b <- read("filtering_summary",qc)
  a <- merge(read("training_density",qc),read("training_summary",qc),by="sample")
  a[, ':='(day=toupper(substr(sample,6,7)),replicate=substring(sample,9))]
  stopifnot(setequal(a$sample,samples),all(a[, .N,by=sample]$N==601),
            all(a[,identical(sort(distance),0:600),by=sample]$V1),
            identical(b$n[2:5],c(nrow(g),sum(g$npas>1),sum(g$valid),nrow(t))),
            setequal(t$native_gene,g[valid & classification=="tandem",native_gene]),
            all(t$fdr==g$fdr[match(t$native_gene,g$native_gene)]),
            all(t$pval.paired==g$pval.paired[match(t$native_gene,g$native_gene)]))
  result <- select_events(t,read("replicate_usage"),read("pas"),read("internal_priming",qc))
  print(result$counts)
  loci <- merge(examples,result$events,by=names(examples),sort=FALSE)
  if(nrow(loci)!=2L || !identical(loci$symbol,examples$symbol))
    stop("Desi1 and Cdk16 must both be eligible at their verified coordinates")
  stopifnot(all(loci$exon_start<=loci$utr_start & loci$utr_end<=loci$exon_end),
            all(loci$utr_start<=pmin(loci$proximal,loci$distal) &
                loci$utr_end>=pmax(loci$proximal,loci$distal)))
  sizes <- read("bam_qc",qc)
  stopifnot(setequal(sizes$sample,samples),nrow(sizes)==6,
            all(sizes$unique_primary==sizes$forward+sizes$reverse),all(sizes$unique_primary>0))
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  # Preserve the original decimal strings across TSV parsing and export.
  original <- fread(file.path(tables,"tandem_utr.tsv"),colClasses="character",na.strings="NA")
  fractions <- fread(file.path(tables,"replicate_usage.tsv"),select=c("gene_id","pas_id","sample","hard_usage"),
                     colClasses="character",na.strings="NA")
  save <- function(x,name) {
    export <- copy(x)
    if("fdr" %in% names(export)) {
      index <- match(export$gene_id,original$gene_id)
      for(field in names(t)[vapply(t,is.double,logical(1))])
        set(export,j=field,value=original[[field]][index])
    }
    if("hard_usage" %in% names(export)) {
      export[,hard_usage:=fractions[export,on=.(gene_id,pas_id,sample),hard_usage]]
    }
    write_tsv(export,dir,name)
  }
  save(result$audit,"exploratory_audit")
  save(result$events,"exploratory_events")
  save(result$counts,"exploratory_filtering")
  save(result$reps,"exploratory_replicate_usage")
  save(loci,"exploratory_selected_loci")
  save(a,"panel_A")
  save(rbind(b[2:5],result$counts[,.(stage,n=total)]),"panel_B")
  cdata <- copy(result$audit)
  cdata[,color:=ifelse(selected,direction,"Other")]
  top <- result$events[!gene_id %in% loci$gene_id][order(-abs(delta_distal_usage),gene_id),
                                                    head(.SD,3),by=direction]
  cdata[,label:=ifelse(gene_id %in% c(loci$gene_id,top$gene_id),symbol,"")]
  save(cdata,"panel_C")
  save(result$reps,"panel_D")
  summary <- c(sprintf("%d matched reference genes. %d successful fits. %d multi-PAS genes.",
                       b$n[1],nrow(g),sum(g$npas>1)),
               sprintf("%d genome-wide paired tests. Minimum BH FDR %.6f. %d below 0.05.",
                       sum(g$valid),min(g$fdr,na.rm=TRUE),sum(g$fdr<.05,na.rm=TRUE)),
               sprintf("%d eligible tandem genes.",nrow(t)),
               result$counts[,sprintf("%s — %d lengthening, %d shortening, %d total.",
                                       stage,lengthening,shortening,total)],
               loci[,sprintf("%s %s (%s) %d → %d, %d nt. D1 %.2f%%, D3 %.2f%%, Δ %+.2f pp.",
                             symbol,chrom,strand,proximal,distal,separation_nt,100*distal_usage_D1,
                             100*distal_usage_D3,100*delta_distal_usage)])
  writeLines(summary,file.path(dir,"summary.txt"))
  list(a=a,b=read_tsv(dir,"panel_B"),c=cdata,d=result$reps,loci=loci,sizes=sizes,
       tested=sum(g$valid),significant=sum(g$fdr<.05,na.rm=TRUE))
}

panel_b <- function(b,significant) {
  note <- if(significant==0) "No genes reached genome-wide FDR < 0.05." else
    sprintf("%d genes reached genome-wide FDR < 0.05.",significant)
  ggplot(b,aes(log10(n),factor(stage,levels=rev(stage))))+
    geom_col(fill="#55758C",width=.65)+
    geom_text(aes(label=format(n,big.mark=",",trim=TRUE)),hjust=-.15,size=2.35)+
    scale_x_continuous(breaks=1:4,labels=c("10","100","1,000","10,000"),limits=c(0,5.25),
                       expand=c(0,0))+
    labs(x="Genes (log scale)",y=NULL,caption=note)+
    theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(size=7),
          plot.caption.position="plot",
          plot.caption=element_text(size=7.5,hjust=0,color="#354C60"))
}

panel_c <- function(x) {
  x <- x[order(selected)]
  ggplot(x,aes(100*distal_usage_D1,100*distal_usage_D3))+
    geom_abline(slope=1,intercept=0,linewidth=.3,color="#34495B")+
    geom_abline(slope=1,intercept=c(-10,10),linetype=2,linewidth=.3,color="grey45")+
    geom_point(aes(color=color,size=selected),alpha=.84)+
    geom_label_repel(data=x[label!=""],aes(label=label,color=color),size=2.25,
                     seed=cfg$seed,box.padding=.3,point.padding=.25,label.padding=unit(.08,"lines"),
                     max.overlaps=Inf,min.segment.length=0,segment.size=.25,
                     max.time=Inf,max.iter=5000)+
    scale_color_manual(values=colors,guide="none")+scale_size_manual(values=c(.75,1.65),guide="none")+
    scale_x_continuous(breaks=seq(0,100,20),limits=c(0,100),expand=c(0,0))+
    scale_y_continuous(breaks=seq(0,100,20),limits=c(0,100),expand=c(0,0))+
    coord_fixed()+labs(x="Distal PAS usage at D1 (%)",y="Distal PAS usage at D3 (%)")
}

panel_d <- function(d) {
  if(!nrow(d)) return(empty(NULL,"No exploratory events"))
  d <- copy(d)
  d[,row:=uniqueN(gene_id)+1L-match(gene_id,unique(gene_id))]
  d[,column:=match(library,labels6)+.22*(library %in% labels6[4:6])]
  labels <- unique(d[,.(row,symbol,direction)])
  groups <- labels[,.(bottom=min(row)-.5,top=max(row)+.5),by=direction]
  ggplot(d,aes(column,row))+
    geom_tile(aes(fill=hard_usage),width=.98)+
    geom_segment(data=groups,aes(x=.29,xend=.29,y=bottom,yend=top,color=direction),
                 inherit.aes=FALSE,linewidth=1.6)+
    scale_color_manual(values=colors,guide="none")+
    scale_fill_viridis_c(limits=c(0,1),breaks=c(0,.5,1),name="Usage")+
    scale_x_continuous(breaks=c(1:3,4:6+.22),labels=labels6,expand=c(0,.16),position="top")+
    scale_y_continuous(breaks=labels$row,labels=labels$symbol,expand=c(0,.5))+
    labs(x=NULL,y=NULL)+
    theme(axis.text.y=element_text(size=6.25,color="#193448",margin=margin(r=4)),
          axis.text.x=element_text(size=7),
          plot.margin=margin(2,4,2,4),
          axis.ticks=element_blank(),axis.line=element_blank(),
          legend.position="right",legend.key.width=unit(2.5,"mm"),
          legend.key.height=unit(8,"mm"),legend.title=element_text(size=7),
          legend.margin=margin(0,0,0,2))
}

locus_data <- function(z,dir) {
  path <- file.path(dir,"coverage.tsv")
  if(!file.exists(path)) stop("Missing portable coverage.tsv. Run pixi run --locked maaper-exploratory-coverage on Linux.")
  cov <- read_tsv(dir,"coverage")
  stopifnot(setequal(cov$gene_id,z$loci$gene_id),setequal(cov$sample,samples),
            !anyDuplicated(cov,by=c("gene_id","sample","position")),
            all(is.finite(cov$cpm) & cov$cpm>=0),all(cov$position==as.integer(cov$position)),
            all(cov$retained_mapped==z$sizes$unique_primary[match(cov$sample,z$sizes$sample)]))
  lapply(1:2,function(i) {
    locus <- z$loci[i]
    x <- cov[gene_id==locus$gene_id]
    x[,offset:=(position-locus$proximal)*ifelse(locus$strand=="+",1,-1)]
    stopifnot(all(x$chrom==locus$chrom & x$strand==locus$strand),
              all(x$offset>=-600 & x$offset<=locus$separation_nt+200),
              nrow(x)==6*(locus$separation_nt+801))
    x <- merge(x,z$d[,.(gene_id,sample,hard_usage,assigned_reads,library)],by=c("gene_id","sample"))
    x <- merge(x,locus,by=c("gene_id","chrom","strand"))
    x[, ':='(day=substr(library,1,2),replicate=substring(library,4))]
    setorder(x,library,offset)
    write_tsv(x,dir,paste0("panel_",LETTERS[i+4]))
    x
  })
}

panel_locus <- function(x) {
  locus <- x[1]
  gap <- locus$separation_nt
  bounds <- c(-600,gap+200)
  orient <- ifelse(locus$strand=="+",1,-1)
  clip <- function(pos) sort(pmax(bounds[1],pmin(bounds[2],orient*(pos-locus$proximal))))
  exon <- clip(c(locus$exon_start,locus$exon_end))
  utr <- clip(c(locus$utr_start,locus$utr_end))
  avg <- x[,.(cpm=mean(cpm)),by=.(day,offset)]
  ymax <- max(x$cpm,0.01)
  axis <- scale_x_continuous(limits=bounds,expand=c(0,0),breaks=c(0,gap),labels=c("P","D"))
  sites <- geom_vline(xintercept=c(0,gap),linetype=2,linewidth=.3,color="grey35")
  track <- ggplot(x,aes(offset,cpm,color=day))+
    geom_line(aes(group=sample),linewidth=.22,alpha=.52)+
    geom_line(data=avg,linewidth=.55)+sites+facet_grid(day~.)+
    scale_color_manual(values=days,guide="none")+axis+
    scale_y_continuous(limits=c(0,ymax),breaks=scales::breaks_pretty(3),expand=expansion(mult=c(0,.07)))+
    labs(x=NULL,y="Coverage (CPM)")+
    theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),axis.line.x=element_blank(),
          strip.text=element_text(size=7),strip.background=element_blank(),
          panel.grid.major.y=element_line(color="#E5EBEF",linewidth=.2),
          plot.margin=margin(2,1,0,3))
  model <- ggplot()+
    annotate("segment",x=exon[1],xend=exon[2],y=.35,yend=.35,linewidth=2.2,color="#B8B8B8")+
    annotate("segment",x=utr[1],xend=utr[2],y=.35,yend=.35,linewidth=1.1,color="#34495B")+
    annotate("segment",x=bounds[1],xend=bounds[2],y=.85,yend=.85,
             arrow=grid::arrow(length=unit(1.6,"mm")),linewidth=.3)+sites+axis+
    scale_y_continuous(limits=c(0,1),expand=c(0,0))+
    labs(x=NULL,y=NULL)+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),
          axis.line=element_blank(),plot.margin=margin(0,1,1,3))
  paired <- ggplot(unique(x[,.(day,replicate,hard_usage)]),aes(day,100*hard_usage))+
    geom_line(aes(group=replicate,linetype=replicate),color="#556675",linewidth=.35)+
    geom_point(aes(color=day),size=1.35)+scale_color_manual(values=days)+
    scale_linetype_manual(values=c(A="solid",B="dashed",C="dotted"))+
    scale_y_continuous(limits=c(0,100),breaks=c(0,50,100))+
    labs(x=NULL,y="Distal usage (%)")+
    theme(legend.position="none",panel.grid.major.y=element_line(color="#E5EBEF",linewidth=.2),
          plot.margin=margin(2,3,2,3))
  wrap_elements(full=track / model + plot_layout(heights=c(5,1))) + paired +
    plot_layout(widths=c(3,1))
}


render <- function(z,dir=destination) {
  views <- locus_data(z,dir)
  panels <- list(plot_density(z$a)+labs(title=NULL),panel_b(z$b,z$significant),
                 panel_c(z$c),panel_d(z$d),panel_locus(views[[1]]),panel_locus(views[[2]]))
  headers <- c("Read-to-PAS distance","APA detection and exploratory selection",
               "Distal PAS usage","Replicate-specific distal PAS usage",
               z$loci[,sprintf("%s   %s (%s)   Δ %+.1f pp",symbol,chrom,strand,100*delta_distal_usage)])
  subtitles <- c("","",sprintf("Lengthening  %d       Shortening  %d",
                              z$c[color=="Lengthening",.N],z$c[color=="Shortening",.N]),
                 "",z$loci[,sprintf("D1 %.1f%%    D3 %.1f%%    P–D %s nt",
                                     100*distal_usage_D1,100*distal_usage_D3,
                                     format(separation_nt,big.mark=","))])
  draw <- function() {
    grid::grid.newpage()
    label <- function(text,x,y,size,bold=FALSE) {
      grid::grid.text(text,x=x,y=y,just=c("left","top"),
                      gp=grid::gpar(fontsize=size,fontface=if(bold) "bold" else "plain",
                                    col="#193448",fontfamily="sans"))
    }
    label("Alternative polyadenylation during early adipocyte differentiation",.04,.98,12,TRUE)
    label("Exploratory analysis of day 3 versus day 1",.04,.95,9)
    for(i in 1:6) {
      row <- (i-1)%/%2+1
      left <- .025+.49*((i-1)%%2)
      top <- c(.916,.668,.254)[row]
      bottom <- c(.678,.266,.018)[row]
      label(LETTERS[i],left,top,11,TRUE)
      label(headers[i],left+.033,top,9,TRUE)
      if(nzchar(subtitles[i])) label(subtitles[i],left+.033,top-.019,7)
      height <- top-bottom-if(nzchar(subtitles[i])) .036 else .021
      grid::pushViewport(grid::viewport(x=left,y=bottom,width=.46,height=height,just=c("left","bottom")))
      print(panels[[i]],newpage=FALSE)
      grid::popViewport()
    }
  }
  name <- file.path(dir,"Figure2_exploratory")
  device <- function(ext,open,...) {
    open(paste0(name,".",ext),width=180/25.4,height=240/25.4,bg="white",...)
    on.exit(dev.off())
    draw()
  }
  if(Sys.info()[["sysname"]]=="Darwin") {
    device("pdf",function(file,...) quartz(type="pdf",file=file,...))
  } else device("pdf",cairo_pdf)
  if(requireNamespace("svglite",quietly=TRUE)) {
    device("svg",svglite::svglite)
  } else {
    if(!nzchar(Sys.which("pdftocairo"))) stop("SVG export requires svglite or pdftocairo")
    status <- system2("pdftocairo",shQuote(c("-svg",paste0(name,".pdf"),paste0(name,".svg"))))
    stopifnot(status==0)
  }
  if(requireNamespace("ragg",quietly=TRUE)) {
    device("png",ragg::agg_png,units="in",res=450)
  } else if(Sys.info()[["sysname"]]=="Darwin") {
    device("png",png,units="in",res=450,type="quartz")
    # Quartz renders at the requested resolution but writes 72 dpi metadata.
    status <- system2("sips",c("-s","dpiWidth","450","-s","dpiHeight","450",shQuote(paste0(name,".png"))))
    stopifnot(status==0)
  } else {
    device("png",png,units="in",res=450,type="cairo")
  }
  writeLines(c("# Figure 2. Alternative polyadenylation during early adipocyte differentiation","",
    "Exploratory analysis of day 3 versus day 1 in DMSO-treated mouse 3T3-L1 cells. Three matched biological pairs (A, B and C) follow the differentiation series.",
    "",sprintf("The original MAAPER paired tests used genome-wide Benjamini–Hochberg correction across %d valid genes before any tandem restriction. %d genes reached FDR < 0.05. Selection was descriptive and independent of p-values and FDR.",z$tested,z$significant),
    "","**A** Original read-to-PAS training densities. Color denotes day and solid, dashed and dotted lines denote A, B and C.",
    "","**B** Cumulative counts. Eligible genes have two sites in a shared terminal exon and annotated 3′ UTR. Selection required an absolute distal usage change of at least 10 percentage points, strict agreement in direction across all three pairs, complete sequence QC with neither site flagged for internal priming, separation of at least 200 nt and at least 50 assigned gene reads in each library.",
    "","**C** D1 and D3 distal usage from condition-level MAAPER mixture proportions (alp_alt). The solid line shows equality and dashed lines mark ±10 percentage points. Green indicates exploratory lengthening, orange shortening and grey other eligible genes. In addition to the two illustrated loci, labels identify up to three genes per direction ranked by absolute change and then gene ID.",
    "","**D** Absolute replicate-specific distal usage from hard assignments (fraclist), ordered by signed D3 minus D1 mixture change within each direction. The colored strip denotes direction. Hard assignments can differ from the condition-level mixture estimates.",
    "","**E–F** Desi1 and Cdk16 were selected post hoc as illustrative examples after inspection of the pilot. They provide neither independent validation nor statistically significant discoveries. Thin traces show strand-specific aligned CIGAR blocks per million retained mapped reads and thick traces show day means. The window runs from 600 nt upstream of the proximal PAS (P) to 200 nt downstream of the distal PAS (D) in transcriptional order. Grey marks the terminal exon and dark blue its annotated 3′ UTR. The paired plots show hard-assignment usage with line types as in A. QuantSeq FWD read ends do not directly identify cleavage positions."),
    paste0(name,"_legend.md"))
}

if(sys.nframe()==0L) {
  z <- prepare()
  if(!identical(commandArgs(TRUE),"prepare")) render(z)
}

source("analysis/apa/maaper/common.R")
library(ggplot2)
library(patchwork)
library(ggrepel)
days <- c(D1="#4477AA",D3="#CC6677")
colors <- c(Lengthening="#009E73",Shortening="#D55E00",Other="#B8B8B8")
theme_set(theme_classic(base_size=8,base_family="sans") +
          theme(plot.title=element_text(size=9,face="bold"),axis.line=element_line(linewidth=.25),
                axis.ticks=element_line(linewidth=.25),axis.text=element_text(color="#333333"),
                legend.title=element_blank(),legend.key.height=unit(3,"mm"),
                legend.key.width=unit(6,"mm"),legend.text=element_text(size=7),
                legend.position="bottom",legend.margin=margin(0,0,0,0),
                plot.margin=margin(5,6,5,5)))
empty <- function(title,message) ggplot()+annotate("text",x=0,y=0,label=message,size=2.7)+
  theme_void(base_size=8)+labs(title=title)+theme(plot.title=element_text(face="bold",size=9))

plot_density <- function(x) {
  ggplot(x,aes(distance,density,color=day,linetype=replicate))+
    geom_line(linewidth=.45)+scale_color_manual(values=days)+
    scale_linetype_manual(values=c(A="solid",B="dashed",C="dotted"))+
    scale_x_continuous(breaks=seq(0,600,100),limits=c(0,600),expand=c(0,0))+
    scale_y_continuous(labels=function(x) sprintf("%.3f",x))+
    labs(title="Read-to-PAS distance",x="Distance upstream of PAS (nt)",y="Estimated density")
}

plot_filter <- function(x) {
  ggplot(x,aes(n,factor(stage,levels=rev(stage))))+
    geom_col(fill="#64839B",width=.67)+geom_text(aes(label=format(n,big.mark=",",trim=TRUE)),
                                                  hjust=-.13,size=2.4)+
    scale_x_continuous(expand=expansion(mult=c(0,.27)))+
    labs(title="APA detection and filtering",x="Genes",y=NULL)+
    theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(size=7))
}

plot_volcano <- function(x) {
  title <- "Differential distal PAS usage"
  if(!nrow(x)) return(empty(title,"No eligible tandem genes"))
  n <- table(factor(x$color,levels=names(colors)))
  ggplot(x,aes(delta_distal_usage,score))+
    geom_vline(xintercept=c(-1,1)*report$effect,linetype=2,linewidth=.3,color="grey50")+
    geom_hline(yintercept=-log10(report$fdr),linetype=2,linewidth=.3,color="grey50")+
    geom_point(aes(color=color,shape=sequence_qc),size=1.35,alpha=.85)+
    geom_text_repel(data=x[label!=""],aes(label=label),size=2.2,seed=cfg$seed,
                    max.overlaps=Inf,min.segment.length=0,box.padding=.25,segment.size=.2)+
    scale_color_manual(values=colors,guide="none")+
    scale_shape_manual(values=c(Clean=16,Flagged=17,Incomplete=4))+
    scale_x_continuous(limits=c(-1,1),breaks=seq(-1,1,.5))+
    labs(title=title,subtitle=sprintf("Shortening  %d      Lengthening  %d",n[2],n[1]),
         x="Change in distal usage (D3 − D1)",y=expression(-log[10]*"(paired FDR)"))+
    theme(plot.subtitle=element_text(size=7))
}

plot_heat <- function(x) {
  title <- "Replicate distal PAS usage"
  if(!nrow(x)) return(empty(title,"No complete, unflagged candidates"))
  ggplot(x,aes(factor(library,levels=labels6),factor(label,levels=rev(unique(label))),fill=hard_usage))+
    geom_tile()+scale_fill_viridis_c(limits=c(0,1),na.value="#E6E6E6",option="C",
                                     breaks=c(0,.5,1),name="Usage")+
    labs(title=title,x=NULL,y=NULL)+
    theme(axis.text.y=element_text(size=5.5),axis.ticks=element_blank(),axis.line=element_blank(),
          legend.key.width=unit(6,"mm"),legend.title=element_text(size=7))
}

plot_locus <- function(x,direction) {
  title <- paste("3′ UTR",tolower(direction))
  if(!nrow(x)) return(empty(title,"No locus met all selection criteria"))
  locus <- x[1]
  orient <- if(locus$strand=="+") 1 else -1
  x[,offset:=orient*(position-proximal)]
  mean <- x[,.(cpm=mean(cpm)),by=.(day,offset)]
  ymax <- max(x$cpm,1)
  bounds <- range(x$offset)
  clip <- function(pos) pmax(bounds[1],pmin(bounds[2],orient*(pos-locus$proximal)))
  exon <- sort(clip(c(locus$exon_start,locus$exon_end)))
  utr <- sort(clip(c(locus$utr_start,locus$utr_end)))
  gap <- abs(locus$distal-locus$proximal)
  pos <- function(p) format(p,big.mark=",",trim=TRUE)
  subtitle <- sprintf("%s  %s (%s)   Δ %+.2f   FDR %.2g\nP %s   D %s",
                      locus$symbol,locus$chrom,locus$strand,locus$delta_distal_usage,locus$fdr,
                      pos(locus$proximal),pos(locus$distal))
  tracks <- ggplot(x,aes(offset,cpm,color=day))+
    geom_line(aes(group=sample),linewidth=.25,alpha=.5)+
    geom_line(data=mean,linewidth=.65)+
    geom_vline(xintercept=c(0,gap),linetype=2,linewidth=.3)+
    facet_grid(day~.)+scale_color_manual(values=days,guide="none")+
    scale_x_continuous(limits=bounds,expand=c(0,0))+
    scale_y_continuous(limits=c(0,ymax),breaks=scales::breaks_pretty(3))+
    labs(title=title,subtitle=subtitle,x=NULL,y="Coverage (CPM)")+
    theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),axis.line.x=element_blank(),
          strip.text=element_text(size=7),strip.background=element_blank(),
          plot.subtitle=element_text(size=7),plot.margin=margin(4,5,0,5))
  annotation <- ggplot()+
    annotate("segment",x=exon[1],xend=exon[2],y=.45,yend=.45,linewidth=2,color="#B8B8B8")+
    annotate("segment",x=utr[1],xend=utr[2],y=.45,yend=.45,linewidth=1,color="#333333")+
    annotate("segment",x=bounds[1],xend=bounds[2],y=.85,yend=.85,
             arrow=grid::arrow(length=unit(1.5,"mm")),linewidth=.3)+
    geom_vline(xintercept=c(0,gap),linetype=2,linewidth=.3)+
    scale_x_continuous(limits=bounds,expand=c(0,0),breaks=c(0,gap),labels=c("P","D"))+
    scale_y_continuous(limits=c(0,1),expand=c(0,0))+
    labs(x="Transcriptional direction",y=NULL)+
    theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.line=element_blank(),
          plot.margin=margin(0,5,4,5))
  tracks / annotation + plot_layout(heights=c(4,1))
}

figure <- function(dir,qc,tables) {
  source_data <- function(x,panel) write_tsv(x,dir,paste0("panel_",panel))
  a <- merge(read_tsv(qc,"training_density"),read_tsv(qc,"training_summary"),by="sample")
  a[, ':='(day=toupper(substr(sample,6,7)),replicate=substring(sample,9))]
  b <- read_tsv(qc,"filtering_summary")
  c <- read_tsv(tables,"tandem_utr")
  c[, ':='(score=-log10(ifelse(fdr==0,report$floor,fdr)),color=ifelse(candidate,direction,"Other"),
           sequence_qc=fcase(flagged,"Flagged",!complete,"Incomplete",default="Clean"),
           label="")]
  c <- c[order(fdr,-abs(delta_distal_usage),gene_id)]
  top <- c[candidate==TRUE,head(.SD,report$labels),by=direction]
  c[native_gene %chin% top$native_gene,label:=symbol]
  clean <- c[candidate & complete & !flagged,head(.SD,report$heatmap_per_direction),by=direction]
  setorder(clean,delta_distal_usage,gene_id)
  usage <- read_tsv(tables,"replicate_usage")
  d <- merge(clean[,.(native_gene,distal,delta_distal_usage,direction)],usage,by="native_gene")
  d <- d[position==distal]
  d[, ':='(library=labels6[match(sample,samples)],label=symbol)]
  if(anyDuplicated(clean$symbol)) d[symbol %chin% clean$symbol[duplicated(clean$symbol)],label:=gene_id]
  setorder(d,delta_distal_usage,gene_id,library)
  stopifnot(nrow(c)==b$n[5],sum(c$candidate)==b$n[7],nrow(d)==6L*nrow(clean),
            uniqueN(d$label)==nrow(clean))
  loci <- read_tsv(tables,"selected_loci")
  coverage <- read_tsv(tables,"coverage")
  views <- lapply(c("Lengthening","Shortening"),function(type) {
    locus <- loci[direction==type]
    x <- merge(locus,coverage,by="gene_id",allow.cartesian=TRUE)
    x[,day:=toupper(substr(sample,6,7))]
    stopifnot(!nrow(locus) || uniqueN(x$sample)==6L)
    x
  })
  data <- list(a,b,c,d,views[[1]],views[[2]])
  for(i in 1:6) source_data(data[[i]],LETTERS[i])
  panels <- list(plot_density(a),plot_filter(b),plot_volcano(c),plot_heat(d),
                 plot_locus(views[[1]],"Lengthening"),plot_locus(views[[2]],"Shortening"))
  # Treat each locus as one panel for tagging.
  panels[5:6] <- lapply(panels[5:6],function(p) if(inherits(p,"patchwork")) wrap_elements(full=p) else p)
  plot <- wrap_plots(panels,ncol=2,heights=c(1,1.2,1.1))+
    plot_annotation(title="Alternative polyadenylation during early adipocyte differentiation",
                    subtitle="Pilot · DMSO · Day 3 versus day 1",tag_levels="A",
                    theme=theme(plot.title=element_text(size=12,face="bold"),
                                plot.subtitle=element_text(size=8)))
  plot <- plot & theme(plot.tag=element_text(face="bold",size=11))
  output <- file.path(dir,"Figure2_pilot")
  save_plot <- function(ext,device) ggsave(paste0(output,".",ext),plot,device=device,
                                          width=report$width_mm,height=report$height_mm,
                                          units="mm",dpi=report$dpi,bg="white")
  pdf_device <- if(Sys.info()[["sysname"]]=="Darwin") {
    function(filename,...) quartz(type="pdf",file=filename,...)
  } else cairo_pdf
  save_plot("pdf",pdf_device)
  save_plot("svg",svglite::svglite)
  save_plot("png",ragg::agg_png)
  stopifnot(all(file.size(paste0(output,c(".pdf",".svg",".png")))>0))
  legend <- c("# Figure 2. Alternative polyadenylation during early adipocyte differentiation",
              "", "Pilot analysis of total forward QuantSeq SLAM-seq reads from DMSO-treated mouse 3T3-L1 cells. Three biological libraries per day. Matching of A, B and C across days is assumed from the study design.",
              "", "MAAPER 1.1.1 used mouse PolyA_DB on GRCm38 and GENCODE M25. The model learns read-to-PAS distances from single-PAS genes and estimates condition-level mixtures. Near-site reads do not directly identify cleavage positions.",
              "", "**A** Native distance densities for the six libraries. Color identifies day and line type identifies replicate.",
              "", "**B** Nested gene counts. The first stage uses MAAPER's matched reference names.",
              "", sprintf("**C** Two selected terminal PASs within a common annotated transcript terminal exon and 3′ UTR. The native paired test required three usable pairs. BH correction covered %d valid genome-wide paired tests before the tandem restriction. With three pairs, multi-site tests may use only the two most abundant PASs.",b$n[4]),
              sprintf("D3 minus D1 distal mixture usage defines direction. Candidates require FDR < %g and absolute change ≥ %.2f. Zero FDR uses a plotting floor of %g. Up to %d labels per direction are ranked by FDR, decreasing absolute change and gene ID.",report$fdr,report$effect,report$floor,report$labels),
              "", "Triangles indicate potential internal priming. The exploratory audit flags ≥12 adenines or ≥6 consecutive adenines in the downstream 20 nt. Crosses mark incomplete sequence unless another site is flagged. The audit also records AATAAA or ATTAAA at −40 to −10 nt.",
              "", sprintf("**D** Up to %d complete, unflagged candidates per direction, ranked as in C and ordered by signed change. Absolute distal fractions derive from hard read assignments. Grey denotes missing values.",report$heatmap_per_direction),
              "", sprintf("**E–F** Highest-ranked complete, unflagged candidate per direction with ≥%d nt separation, ≥%d assigned reads per library and concordant changes in all three pairs. Thin lines show individual strand-specific coverage normalized per million retained reads. Thick lines show day means. Grey marks the terminal exon and dark grey its annotated 3′ UTR. P and D mark proximal and distal sites in transcriptional order.",report$min_spacing,report$min_assigned))
  writeLines(legend,file.path(dir,"Figure2_legend.md"))
  capture.output(sessionInfo(),file=file.path(dir,"session.txt"))
}

if(sys.nframe()==0L) figure(commandArgs(TRUE)[1],file.path(out,"qc"),file.path(out,"tables"))

library(data.table)
local({
  source("analysis/sensitivity/calibration_audit/eligibility_check.R",local=TRUE)
  # The alphabetically first gene appears only on day 5. This is the
  # encounter order produced by grouping an XF-sorted stability table.
  paired <- data.table(XF=c("a",rep("b",4),rep("c",4),"d"),
                       day=c(5L,1L,3L,5L,7L,1L,3L,5L,7L,7L),
                       n_pairs_production=2L,n_pairs_F100=3L)
  paired[XF=="c" & day==3L,n_pairs_F100:=NA_integer_]
  stability <- paired[,.(measure="apparent",production=sum(!is.na(n_pairs_production)),
                         F100=sum(!is.na(n_pairs_F100))),by=day]
  eligibility <- data.table(stage="raw",contrast=paste(c(1,3,5,7),"vs -2"),
                            production=c(2L,2L,3L,3L),F100=c(2L,1L,3L,3L))
  genes <- CJ(XF=letters[1:4],day=c(1L,3L,5L,7L))
  genes <- merge(genes,paired,by=c("XF","day"),all.x=TRUE)
  genes[, `:=`(stage="raw",contrast=paste(day,"vs -2"),
              pairs_production=fcoalesce(n_pairs_production,1L),pairs_F100=fcoalesce(n_pairs_F100,1L))]
  genes[, `:=`(eligible_production=pairs_production>=2L,eligible_F100=pairs_F100>=2L)]
  tables <- new.env()
  write_audit <- function(tab,name) tables[[name]] <- copy(tab)
  check <- function(s=stability,e=eligibility,g=genes) check_eligibility(s,e,paired,g)
  rejects <- function(...) inherits(try(check(...),silent=TRUE),"try-error")
  stopifnot(identical(stability$day,c(5L,1L,3L,7L)),
            !all(stability$production==eligibility$production))
  valid <- check(e=eligibility[c(4,2,1,3)])
  stopifnot(nrow(valid)==8L,all(valid$difference==0),
            identical(valid,check(stability[4:1],eligibility[4:1])))
  stopifnot(rejects(stability[-1]),rejects(e=eligibility[-1]),
            rejects(rbind(stability,stability[1])),rejects(e=rbind(eligibility,eligibility[1])),
            rejects(copy(stability)[1,day:=NA_integer_]),
            rejects(e=copy(eligibility)[1,contrast:=NA_character_]),
            rejects(e=copy(eligibility)[1,contrast:="1 vs 0"]),
            rejects(copy(stability)[1,F100:=NA_integer_]))
  # A genuine missing F100 test must fail strictly and retain the XF evidence.
  changed <- copy(genes)[day==3L & XF=="c",`:=`(pairs_F100=2L,eligible_F100=TRUE)]
  stopifnot(rejects(e=copy(eligibility)[contrast=="3 vs -2",F100:=2L],g=changed))
  delta <- tables[["eligibility_check.tsv"]]
  problem <- tables[["eligibility_discrepancies.tsv"]]
  stopifnot(nrow(delta[difference!=0])==1L,delta[day==3L & branch=="F100",difference]==-1L,
            nrow(problem)==1L,problem$XF=="c",problem$day==3L,problem$branch=="F100",
            is.na(problem$stability_pairs),problem$eligibility_pairs==2L,problem$eligible,!problem$tested)
  stopifnot(rejects(copy(stability)[day==5L,production:=4L]),
            nrow(tables[["eligibility_discrepancies.tsv"]])==0L)
  cat("Eligibility regression checks passed\n")
})

# The paired model and the support audit can encounter days in different
# orders. Only the four raw baseline contrasts enter this comparison.
check_eligibility <- function(stability_summary, eligibility_summary, paired, eligible) {
  branches <- c("production","F100")
  expected <- CJ(day=c(1L,3L,5L,7L),branch=branches)
  contrasts <- paste(unique(expected$day),"vs -2")
  apparent <- stability_summary[measure=="apparent"]
  raw <- eligibility_summary[stage=="raw" & !contrast %in% c("3 vs 1","five_days","all_15")]
  raw[,day:=unique(expected$day)[match(contrast,contrasts)]]
  counts <- function(x, name) {
    tab <- melt(x,id.vars="day",measure.vars=branches,variable.name="branch",
                value.name=name,variable.factor=FALSE)
    keys <- c("day","branch")
    if (anyNA(tab) || anyDuplicated(tab,by=keys) || nrow(tab)!=nrow(expected) ||
        nrow(tab[!expected,on=keys]) || nrow(expected[!tab,on=keys])) {
      print(tab)
      stop("Missing, duplicate, unexpected or NA baseline comparison in ",name)
    }
    tab
  }
  diagnostic <- merge(counts(apparent,"stability_count"),counts(raw,"eligibility_count"),
                      by=c("day","branch"))
  diagnostic[,difference:=stability_count-eligibility_count]
  print(diagnostic)
  write_audit(diagnostic,"eligibility_check.tsv")
  if (any(diagnostic$difference!=0)) {
    differences <- rbindlist(lapply(which(diagnostic$difference!=0),function(i) {
      target <- diagnostic$day[i]
      branch <- diagnostic$branch[i]
      model <- paired[day==target,.(XF,stability_pairs=get(paste0("n_pairs_",branch)))]
      support <- eligible[stage=="raw" & contrast==paste(target,"vs -2"),
                          .(XF,eligibility_pairs=get(paste0("pairs_",branch)),
                            eligible=get(paste0("eligible_",branch)))]
      genes <- merge(model,support,by="XF",all=TRUE)
      genes[,tested:=!is.na(stability_pairs)]
      genes <- genes[is.na(eligible) | tested!=eligible | (tested & stability_pairs!=eligibility_pairs)]
      genes[, `:=`(day=target,branch=branch)]
      genes
    }))
    write_audit(differences,"eligibility_discrepancies.tsv")
    if (nrow(differences)) print(differences) else
      message("No gene-level disagreement found. Check the summary counts.")
  }
  stopifnot(all(diagnostic$stability_count==diagnostic$eligibility_count))
  invisible(diagnostic)
}

# Replay only the production raw-kinetics model. Adjusted support is
# descriptive and does not change the stability estimand.
baseline_fit <- run_model(production$raw_kinetics,fit=TRUE)
candidate_fit <- run_model(candidate$raw_kinetics,fit=TRUE)
if (!fixture) {
  for (type in c("paired","overall")) {
    path <- if (type=="paired") "results/stability.tsv" else "results/stability_overall.tsv"
    previous <- fread(path)
    current <- baseline_fit[[type]]
    index <- if (type=="paired") c("XF","day") else "XF"
    setorderv(previous,index)
    setorderv(current,index)
    stopifnot(setequal(names(previous),names(current)),!anyDuplicated(previous,by=index))
    for (name in names(previous)) {
      if (!isTRUE(all.equal(previous[[name]],current[[name]],tolerance=1e-6))) {
        stop("Reconstructed production stability differs from ",path," in ",name)
      }
    }
  }
}

paired <- merge(baseline_fit$paired,candidate_fit$paired,by=c("XF","day"),
                all=TRUE,suffixes=c("_production","_F100"))
paired[, day:=unname(day_label[day])]
paired[, `:=`(tested_production=!is.na(n_pairs_production),tested_F100=!is.na(n_pairs_F100))]
paired[, both:=tested_production & tested_F100]
stopifnot(all(paired$day %in% day_label[days]))
paired[, `:=`(call_changed=both & call_production!=call_F100,
              relative_call_changed=both & relative_call_production!=relative_call_F100,
              robust_changed=both & reference_robust_production!=reference_robust_F100)]
write_audit(paired,"stability.tsv.gz")

contrast_stats <- function(effect, fdr, measure) {
  a <- paired[[paste0(effect,"_production")]]
  b <- paired[[paste0(effect,"_F100")]]
  qa <- paired[[paste0(fdr,"_production")]]
  qb <- paired[[paste0(fdr,"_F100")]]
  tab <- paired[,.(day,both,tested_production,tested_F100)]
  tab[, `:=`(a=a,b=b,hit_a=is.finite(qa) & qa<cfg$fdr,hit_b=is.finite(qb) & qb<cfg$fdr)]
  tab[, .(measure=measure,production=sum(tested_production),F100=sum(tested_F100),
          gained=sum(!tested_production & tested_F100),lost=sum(tested_production & !tested_F100),
          both=sum(both),direction_changed=sum(both & sign(a)!=sign(b),na.rm=TRUE),
          sign_reversed=sum(both & a*b<0,na.rm=TRUE),
          max_abs_log2_difference=if (any(both)) max(abs(b-a)[both],na.rm=TRUE) else NA_real_,
          significant_production=sum(hit_a),significant_F100=sum(hit_b),
          significance_gained=sum(both & !hit_a & hit_b),significance_lost=sum(both & hit_a & !hit_b),
          significant_reversals=sum(both & hit_a & hit_b & a*b<0,na.rm=TRUE)),by=day]
}
stability_summary <- rbindlist(list(
  contrast_stats("halflife_log2FC","stability_FDR","apparent"),
  contrast_stats("relative_halflife_log2FC","relative_FDR","relative"),
  contrast_stats("broad_log2FC","broad_FDR","broad")
))
write_audit(stability_summary,"stability_summary.tsv")
for (branch in c("production","F100")) {
  raw <- eligibility_summary[stage=="raw"]
  stopifnot(all(stability_summary[measure=="apparent"][[branch]]==
                raw[[branch]][match(paste(day_label[days],"vs -2"),raw$contrast)]))
}
calls <- paired[,.(apparent_changed=sum(call_changed),relative_changed=sum(relative_call_changed),
                   robust_changed=sum(robust_changed),
                   apparent_hits_production=sum(call_production!="inconclusive",na.rm=TRUE),
                   apparent_hits_F100=sum(call_F100!="inconclusive",na.rm=TRUE),
                   relative_hits_production=sum(relative_call_production!="inconclusive",na.rm=TRUE),
                   relative_hits_F100=sum(relative_call_F100!="inconclusive",na.rm=TRUE)),by=day]
write_audit(calls,"stability_calls.tsv")
overall <- merge(baseline_fit$overall,candidate_fit$overall,by="XF",all=TRUE,
                 suffixes=c("_production","_F100"))
overall[, `:=`(tested_production=XF %in% baseline_fit$overall$XF,
               tested_F100=XF %in% candidate_fit$overall$XF)]
overall[, `:=`(significant_production=is.finite(FDR_production) & FDR_production<cfg$fdr,
               significant_F100=is.finite(FDR_F100) & FDR_F100<cfg$fdr)]
write_audit(overall,"stability_overall.tsv.gz")
write_audit(overall[,.(production=sum(tested_production),F100=sum(tested_F100),
                       significant_production=sum(significant_production),
                       significant_F100=sum(significant_F100),
                       significance_gained=sum(tested_production & tested_F100 & !significant_production & significant_F100),
                       significance_lost=sum(tested_production & tested_F100 & significant_production & !significant_F100))],
            "stability_overall_summary.tsv")

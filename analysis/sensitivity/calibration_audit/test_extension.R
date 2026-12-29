stopifnot(nrow(factorial)==120L, nrow(setting_summary)==8L,
          all(setting_summary$libraries==15L),all(setting_summary$converged==15L),
          all(factorial$delta_logposterior<=1e-4),
          all(factorial[setting=="F111",as_good_as_B]),
          all(factorial[setting=="F000",factr==1e7 & ndeps==1e-3 & maxit==100L]),
          all(factorial[setting=="F111",factr==1e4 & ndeps==1e-5 & maxit==400L]),
          all(factorial[,uniqueN(observed_ge3)==1L & uniqueN(observed_ge4)==1L,by=sample]$V1))
if (mode %in% c("downstream","f100")) {
  stopifnot(nrow(dropout)==15L,all(downstream_summary$rows==600L),
            all(downstream_summary[table=="raw_fractions" & field=="n",max_abs]==0),
            all(downstream_summary[table=="adjusted_kinetics" & field=="kdeg",max_abs]>0))
  test <- data.table(sample="DMSO_d0_A",XF=c("a","b","c"),thalf=c(Inf,1,NA_real_))
  changed <- copy(test)
  changed[,thalf:=c(1,0,Inf)]
  result <- compare_tables(test,changed[3:1],"test")
  stopifnot(result$stats$finite_pairs==1L,result$stats$infinite_changed==2L,
            result$stats$missing_changed==1L,result$stats$zero_changed==1L,
            is.na(result$detail$thalf_delta[1]),result$detail$thalf_delta[2]==-1)
}
if (mode=="f100") {
  # Two usable samples at each day do not imply two matched pairs.
  probe <- copy(production$raw_kinetics[XF=="G001"])
  probe[, `:=`(n=30L,log_kdeg=0,se_log_kdeg=.5,ci_upper_thalf=2,ci_lower_thalf=.1)]
  probe[sample %in% c("DMSO_d0_C","DMSO_d1_A"),n:=29L]
  probe[sample=="DMSO_d3_A",se_log_kdeg:=0]
  probe[sample=="DMSO_d5_A",ci_upper_thalf:=Inf]
  probe[sample=="DMSO_d7_A",ci_lower_thalf:=0]
  status <- run_model(probe)
  check <- eligibility(status)
  stopifnot(check[contrast=="five_days",eligible], !check[contrast=="all_15",eligible],
            check[contrast=="1 vs -2",pairs]==1L, !check[contrast=="1 vs -2",eligible],
            check[contrast=="3 vs 1",pairs]==2L, check[contrast=="3 vs 1",eligible],
            all(check[contrast %in% c("3 vs -2","5 vs -2","7 vs -2"),pairs]==1L))
  stopifnot(nrow(support)==1200L, nrow(eligibility_summary)==14L,
            nrow(series)==6L, nrow(interaction_summary)==2L,
            all(medians[group=="Adipogenesis",members]==20L),
            all(medians[group=="EMT",members]==23L),
            nrow(hallmark_data[symbol=="Adipoq"])==30L,
            nrow(adipoq)==30L, all(is.finite(adipoq$fraction_highTC_delta)),
            all(adipoq$kdeg_delta==adipoq$kdeg_F100-adipoq$kdeg_production),
            all(selected$setting=="F100"), all(candidate_rates$pnew==selected$pnew),
            all(abs(interaction_summary$delta_log2)<1e-3))
  complete <- support[stage=="raw" & usable_F100==TRUE,.N,by=XF][N==15L,XF]
  stopifnot(all(eligible[contrast=="all_15" & stage=="raw",eligible_F100==(XF %in% complete)]))
  if (exists("stability_summary")) {
    stopifnot(nrow(stability_summary)==12L,nrow(calls)==4L,
              all(fread(file.path(out,"eligibility_check.tsv"))$difference==0),
              nrow(baseline_fit$overall)==eligibility_summary[stage=="raw" & contrast=="five_days",production])
    print(stability_summary[,.(day,measure,production,F100,sign_reversed,significance_gained,significance_lost)])
    print(calls)
  }
}
cat("Synthetic extension checks passed\n")

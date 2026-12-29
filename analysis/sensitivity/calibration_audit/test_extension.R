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
  stopifnot(nrow(support)==1200L, nrow(eligibility_summary)==14L,
            nrow(series)==6L, nrow(interaction_summary)==2L,
            all(medians[group=="Adipogenesis",members]==20L),
            all(medians[group=="EMT",members]==23L),
            nrow(hallmark_data[symbol=="Adipoq"])==30L,
            nrow(adipoq)==30L, all(is.finite(adipoq$fraction_highTC_delta)),
            all(adipoq$kdeg_delta==adipoq$kdeg_F100-adipoq$kdeg_production),
            all(selected$setting=="F100"), all(candidate_rates$pnew==selected$pnew),
            all(abs(interaction_summary$delta_log2)<1e-3))
  stopifnot(all(eligible[contrast=="all_15" & stage=="raw",eligible_F100] ==
                (eligible[contrast=="all_15" & stage=="raw", XF] %in%
                   support[stage=="raw" & usable_F100==TRUE,.N,by=XF][N==15L,XF])))
  if (exists("stability_summary")) {
    stopifnot(nrow(stability_summary)==12L,nrow(calls)==4L,
              all(stability_summary[measure=="apparent",production]==
                  eligibility_summary[stage=="raw" & contrast %in% paste(c(1,3,5,7),"vs -2"),production]),
              nrow(baseline_fit$overall)==eligibility_summary[stage=="raw" & contrast=="five_days",production])
    print(stability_summary[,.(day,measure,production,F100,sign_reversed,significance_gained,significance_lost)])
    print(calls)
  }
}
cat("Synthetic extension checks passed\n")

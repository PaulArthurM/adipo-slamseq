stopifnot(nrow(factorial)==120L, nrow(setting_summary)==8L,
          all(setting_summary$libraries==15L),all(setting_summary$converged==15L),
          all(factorial$delta_logposterior<=1e-4),
          all(factorial[setting=="F111",as_good_as_B]),
          all(factorial[setting=="F000",factr==1e7 & ndeps==1e-3 & maxit==100L]),
          all(factorial[setting=="F111",factr==1e4 & ndeps==1e-5 & maxit==400L]),
          all(factorial[,uniqueN(observed_ge3)==1L & uniqueN(observed_ge4)==1L,by=sample]$V1))
if (mode=="downstream") {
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
cat("Synthetic extension checks passed\n")

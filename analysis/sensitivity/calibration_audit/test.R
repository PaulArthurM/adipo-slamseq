stopifnot(length(libraries)==15L, all(vapply(libraries, function(d) sum(d$n)==2000, logical(1))),
          nrow(attempts)==15L*102L, nrow(summary)==75L, nrow(comparisons)==75L,
          all(gates$native_parity), all(gates$production_gate=="passed"),
          all(summary[experiment=="E",delta_saved_pnew]==0),
          all(attempts[eligible==TRUE,pnew>=pold]), all(attempts[eligible==TRUE,high_weight] %between% c(0,1)),
          all(discrepancies$nonfinite==0), max(abs(objectives$tcmml_delta))<1e-4,
          max(abs(objectives$custom_delta))<1e-4,
          all(attempts[experiment=="A",logposterior]==attempts[experiment=="C" & start_id==1,logposterior]),
          all(attempts[experiment=="B",logposterior]==attempts[experiment=="D" & start_id==1,logposterior]),
          all(summary[experiment=="E",near_best]>=2),
          all(file.exists(file.path(out,c("diagnostics.pdf","attempts.tsv","summary.tsv",
                                           "comparisons.tsv","objectives.tsv","discrepancies.tsv")))))
stopifnot(identical(ordered(c(2,-7,-3)),c(-2,-3,-7)),
          inherits(try(capture_joint(function() NULL),silent=TRUE),"try-error"))
failed <- timed(initial, function() stop("synthetic optimizer error"))
failed_row <- attempt_row(failed,"D",1L,libraries[[1]],prepared[[1]]$fn)
stopifnot(failed_row$convergence!=0, is.na(failed_row$pnew), is.na(failed_row$functions),
          failed_row$message=="synthetic optimizer error")
stopifnot(all(attempts[experiment=="D",start_id]==attempts[experiment=="E" & start_id>0,start_id]),
          all(attempts[experiment=="D",init_rate1]==attempts[experiment=="E" & start_id>0,init_rate1]))
stopifnot(all(objectives[point=="boundary",.N,by=sample]$N==8),
          all(objectives[point=="near_equal",.N,by=sample]$N==3))
swapped <- objectives[point=="solution_swapped"]
original <- objectives[point=="solution"]
stopifnot(max(abs(swapped$native-original$native))<1e-4)
cat("Synthetic calibration checks passed for 15 libraries. Maximum absolute discrepancies\n")
print(discrepancies[, .(tcmml=max(max_tcmml_delta),custom=max(max_custom_delta))])
print(comparisons[, .(largest_gain=max(delta_logposterior)),by=difference])

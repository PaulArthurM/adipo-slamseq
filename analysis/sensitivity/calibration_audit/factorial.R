# One native start throughout. The previous A–E fits supply a fixed reference.
controls <- CJ(factr=c(1e7,1e4),ndeps=c(1e-3,1e-5),maxit=c(100L,400L))
controls[, setting := sprintf("F%d%d%d", as.integer(factr==1e4),
                              as.integer(ndeps==1e-5),as.integer(maxit==400L))]
controls[, changed := (factr==1e4)+(ndeps==1e-5)+(maxit==400L)]
setorder(controls,changed,setting)

previous_best <- function(prep, history) {
  d <- prep$data
  id <- d$sample[1]
  old <- history[sample==id]
  stopifnot(nrow(old)==102L, !anyDuplicated(old,by=c("experiment","start_id")),
            identical(as.integer(table(factor(old$experiment,levels=LETTERS[1:5]))),
                      c(1L,1L,33L,33L,34L)),
            all(old$observed_ge3==sum(d$n[d$TC>=3])),all(old$observed_ge4==sum(d$n[d$TC>=4])))
  candidates <- old[convergence==0 & is.finite(logposterior)]
  stopifnot(nrow(candidates)>0L)
  # Evaluate all eligible prior solutions on today's exact pinned closure.
  scores <- vapply(seq_len(nrow(candidates)),function(i) {
    -prep$fn(c(candidates$final_weight[i],candidates$final_rate1[i],candidates$final_rate2[i]))
  },numeric(1))
  stopifnot(all(is.finite(scores)),max(abs(scores-candidates$logposterior))<1e-4)
  best <- candidates[which.max(scores)]
  data.table(sample=id, previous_best=max(scores), previous_arm=best$experiment,
             previous_start=best$start_id, previous_pold=best$pold,
             previous_pnew=best$pnew,previous_weight=best$high_weight,
             previous_ge3=best$expected_ge3,previous_ge4=best$expected_ge4)
}

single_fit <- function(prep, settings) {
  control <- list(factr=settings$factr, ndeps=rep(settings$ndeps,3), maxit=settings$maxit)
  trial <- timed(initial,function() optim(initial,prep$fn,method="L-BFGS-B",
                                         lower=lower,upper=upper,hessian=TRUE,control=control))
  if (settings$setting=="F000") stopifnot(identical(trial$fit,prep$a$fit))
  row <- attempt_row(trial,settings$setting,1L,prep$data,prep$fn)
  cbind(settings,row[, !"experiment",with=FALSE])
}

check_prior_arms <- function(rows, history) {
  for (arm in c("A","B")) {
    code <- if (arm=="A") "F000" else "F111"
    current <- rows[setting==code]
    prior <- history[experiment==arm][match(current$sample,sample)]
    stopifnot(nrow(current)==15L,identical(current$sample,prior$sample),
              all(current$convergence==prior$convergence),
              all(current$functions==prior$functions), all(current$gradients==prior$gradients))
    for (col in c("final_weight","final_rate1","final_rate2","pold","pnew","high_weight")) {
      stopifnot(max(abs(current[[col]]-prior[[col]]))<1e-10)
    }
    stopifnot(max(abs(current$logposterior-prior$logposterior))<1e-4)
  }
}

factorial_results <- function(prepared, history, saved) {
  reference <- rbindlist(lapply(prepared,previous_best,history=history))
  rows <- rbindlist(lapply(prepared,function(prep) {
    rbindlist(lapply(seq_len(nrow(controls)),function(i) single_fit(prep,controls[i])))
  }))
  check_prior_arms(rows,history)
  rows <- merge(rows,reference,by="sample")
  rows <- merge(rows,saved[,.(sample,saved_pold,saved_pnew,saved_weight)],by="sample")
  rows[, `:=`(delta_logposterior=logposterior-previous_best,
             delta_pold=pold-previous_pold,delta_pnew=pnew-previous_pnew,
             delta_weight=high_weight-previous_weight,
             delta_saved_pold=pold-saved_pold, delta_saved_pnew=pnew-saved_pnew,
             delta_saved_weight=high_weight-saved_weight,
             delta_ge3=expected_ge3-previous_ge3,delta_ge4=expected_ge4-previous_ge4,
             residual_ge3=observed_ge3-expected_ge3,residual_ge4=observed_ge4-expected_ge4)]
  rows[, converged := convergence==0 & is.finite(logposterior) & is.finite(high_weight)]
  rows[, within_001 := converged & delta_logposterior>=-0.01]
  rows[, within_1e5 := converged & delta_logposterior>=-1e-5]
  rows[, `:=`(delta_B_logposterior=logposterior-logposterior[setting=="F111"],
             delta_B_pold=pold-pold[setting=="F111"],delta_B_pnew=pnew-pnew[setting=="F111"],
             delta_B_weight=high_weight-high_weight[setting=="F111"]),by=sample]
  rows[, as_good_as_B := converged & delta_B_logposterior>=-1e-5]
  setorder(rows,changed,setting,sample)
  rows
}

summarize_factorial <- function(rows) {
  max_abs <- function(x) if (any(is.finite(x))) max(abs(x[is.finite(x)])) else NA_real_
  rows[, .(libraries=.N, converged=sum(converged), within_001=sum(within_001),
           within_1e5=sum(within_1e5), as_good_as_B=sum(as_good_as_B),
           worst_gap=if (any(is.finite(delta_logposterior))) min(delta_logposterior,na.rm=TRUE) else NA_real_,
           max_abs_pold=max_abs(delta_pold),max_abs_pnew=max_abs(delta_pnew),
           max_abs_weight=max_abs(delta_weight),max_abs_saved_pnew=max_abs(delta_saved_pnew),
           max_abs_B_pold=max_abs(delta_B_pold),max_abs_B_pnew=max_abs(delta_B_pnew),
           max_abs_B_weight=max_abs(delta_B_weight),
           max_abs_ge3=max_abs(delta_ge3),max_abs_ge4=max_abs(delta_ge4),
           max_functions=max_abs(functions),max_gradients=max_abs(gradients),
           boundary_hits=sum(weight_bound!="none" | rate1_bound!="none" | rate2_bound!="none",na.rm=TRUE)),
       by=.(setting,changed,factr,ndeps,maxit)]
}

if (mode=="factorial" || fixture) {
  factorial <- factorial_results(prepared,attempts,saved)
  setting_summary <- summarize_factorial(factorial)
  fwrite(factorial,file.path(out,"factorial.tsv"),sep="\t",na="NA")
  fwrite(setting_summary,file.path(out,"factorial_summary.tsv"),sep="\t",na="NA")
  print(setting_summary[,.(setting,changed,converged,within_001,within_1e5,as_good_as_B,worst_gap)])
  sufficient <- setting_summary[within_1e5==15L & as_good_as_B==15L]
  if (nrow(sufficient)) {
    cat("Minimum settings meeting both objective checks:",sufficient[changed==min(changed),setting],"\n")
  } else {
    cat("No setting met both objective checks in every library.\n")
  }
} else {
  factorial <- fread(file.path(previous_dir,"factorial.tsv"))
  check_prior_arms(factorial,attempts)
  # Confirm that the selected saved fit still belongs to these masked counts.
  target <- if (mode=="f100") "F100" else "F111"
  for (prep in prepared) {
    row <- factorial[setting==target & sample==prep$data$sample[1]]
    stopifnot(nrow(row)==1L,abs(prep$fn(c(row$final_weight,row$final_rate1,row$final_rate2))+
                                row$logposterior)<1e-4)
  }
}

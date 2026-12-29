library(data.table)
setDTthreads(1)
args <- commandArgs(TRUE)
out <- args[1]
fixture <- args[2] == "test"
mode <- args[3]
audit_dir <- "analysis/sensitivity/calibration_audit"
previous_dir <- "results/qc/calibration_audit"
source("workflow/multistart.R")

# The launcher verifies the archive before supplying these four definitions.
verified <- new.env(parent=baseenv())
if (fixture && mode %in% c("downstream","f100")) {
  for (pkg in c("dplyr","magrittr","rlang","purrr","tidyr","ggplot2")) {
    suppressPackageStartupMessages(library(pkg,character.only=TRUE))
  }
  verified <- new.env(parent=globalenv())
  verified$.datatable.aware <- TRUE
}
invisible(eval(parse(file="stdin"), verified))
package <- verified
if (!fixture) {
  .libPaths(c(normalizePath("work/R"), .libPaths()))
  package <- loadNamespace("EZbakR", lib.loc="work/R")
  stopifnot(as.character(getNamespaceVersion(package)) == "1.0.0")
  for (name in ls(verified)) {
    installed <- get(name, package, inherits=FALSE)
    original <- verified[[name]]
    stopifnot(identical(formals(installed), formals(original), ignore.srcref=TRUE),
              identical(body(installed), body(original), ignore.srcref=TRUE))
  }
}
native <- package$fit_tcmm
initial <- c(0, -2, -6.5)
lower <- rep(-9, 3)
upper <- c(9, 0, 0)
tight <- list(factr=1e4, ndeps=rep(1e-5, 3), maxit=400)

# Return the actual closure at the joint optimizer call, before optimization.
# Only this local copy is edited. Reject any other call shape.
capture_joint <- function(fitter) {
  target <- quote(stats::optim(par=init, fn=fn_3d, hessian=TRUE,
                               method="L-BFGS-B", lower=lower_bound, upper=upper_bound))
  matches <- 0L
  replace_call <- function(expr) {
    if (identical(expr, target)) {
      matches <<- matches + 1L
      return(quote(return(list(fn=fn_3d, init=init, lower=lower_bound, upper=upper_bound))))
    }
    if (is.call(expr)) {
      for (i in seq_along(expr)) expr[[i]] <- replace_call(expr[[i]])
    }
    expr
  }
  body(fitter) <- replace_call(body(fitter))
  stopifnot(matches == 1L)
  fitter
}
joint <- capture_joint(native)

gene_counts <- function(cb, samples) {
  stopifnot(setequal(cb$sample, samples), !anyNA(cb[, .(TC, nT, n)]),
            all(cb$TC >= 0 & cb$TC <= cb$nT & cb$n > 0),
            all(cb$TC %% 1 == 0 & cb$nT %% 1 == 0 & cb$n %% 1 == 0))
  # Same two aggregation levels as genes.R and multistart.R.
  cb[!is.na(XF) & !XF %in% c("", "NA", "__no_feature") & !grepl("+", XF, fixed=TRUE),
     .(n=sum(n)), by=.(sample, XF, TC, nT)]
}

aggregate_reads <- function(genes, samples) {
  dist <- genes[, .(n=sum(as.numeric(n))), by=.(sample, nT, TC)]
  stopifnot(setequal(dist$sample, samples), all(dist[, sum(n*TC), by=sample]$V1 > 0))
  setorder(dist, sample, nT, TC)
  split(dist, by="sample")
}

ordered <- function(x) {
  if (isTRUE(x[2] < x[3])) c(-x[1], x[3], x[2]) else x
}

timed <- function(start, run) {
  begin <- proc.time()[["elapsed"]]
  fit <- tryCatch(run(), error=function(err) {
    list(par=rep(NA_real_, 3), value=NA_real_, convergence=1L, message=conditionMessage(err))
  })
  list(start=start, fit=fit, seconds=proc.time()[["elapsed"]] - begin)
}

native_fit <- function(d) {
  timed(initial, function() native(d$TC, d$nT, d$n, Poisson=FALSE, return_fit=TRUE))
}

prepare_library <- function(d) {
  model <- joint(d$TC, d$nT, d$n, Poisson=FALSE, return_fit=TRUE)
  stopifnot(identical(model$init, initial), identical(model$lower, lower),
            identical(model$upper, upper), is.function(model$fn))
  reference <- native_fit(d)
  a <- timed(initial, function() optim(initial, model$fn, method="L-BFGS-B",
                                      lower=lower, upper=upper, hessian=TRUE))
  # Gate all libraries before any B–E experiments.
  stopifnot(identical(a$fit, reference$fit), is.finite(a$fit$value),
            identical(a$fit$value, model$fn(a$fit$par)))
  list(data=d, fn=model$fn, a=a)
}

# Instrument the production function through a private environment. Its native
# candidate and all custom attempts run unchanged, including its selection gate.
custom_reference <- function(d) {
  attempts <- list()
  recorded <- function(start, run) {
    trial <- timed(start, run)
    attempts[[length(attempts)+1L]] <<- trial
    if (is.na(trial$fit$value)) stop(trial$fit$message)
    trial$fit
  }
  local_fit <- fit_library
  hooks <- new.env(parent=environment(local_fit))
  hooks$getFromNamespace <- function(name, ns) {
    stopifnot(name == "fit_tcmm", ns == "EZbakR")
    function(...) recorded(initial, function() native(...))
  }
  hooks$optim <- function(par, fn, ...) {
    hooks$objective <- fn
    recorded(par, function() stats::optim(par, fn, ...))
  }
  environment(local_fit) <- hooks
  result <- tryCatch(local_fit(d), error=function(err) conditionMessage(err))
  stopifnot(length(attempts) == 34L)
  list(attempts=attempts, objective=hooks$objective, result=result)
}

attempt_row <- function(trial, experiment, index, d, fn) {
  fit <- trial$fit
  x <- fit$par
  z <- ordered(x)
  p <- plogis(z)
  if (all(is.finite(x))) {
    stopifnot(p[2] >= p[3], isTRUE(all.equal(p[1], if (x[2] < x[3]) 1-plogis(x[1]) else plogis(x[1]))))
  }
  if (isTRUE(p[2] == p[3])) p[1] <- NA_real_
  prior <- sum(dnorm(z, c(0,-2.94,-6.5), c(1.7,.3,.5), log=TRUE))
  posterior <- if (all(is.finite(x))) -fn(x) else NA_real_
  predicted <- function(j) sum(d$n * (p[1]*pbinom(j-1,d$nT,p[2],lower.tail=FALSE) +
                                      (1-p[1])*pbinom(j-1,d$nT,p[3],lower.tail=FALSE)))
  count <- function(name) if (is.null(fit$counts)) NA_integer_ else fit$counts[[name]]
  hit <- function(i) if (!is.finite(x[i])) NA_character_ else if (x[i] == lower[i]) "lower" else
    if (x[i] == upper[i]) "upper" else "none"
  data.table(sample=d$sample[1], experiment, start_id=index,
             init_weight=trial$start[1], init_rate1=trial$start[2], init_rate2=trial$start[3],
             final_weight=x[1], final_rate1=x[2], final_rate2=x[3],
             pold=p[3], pnew=p[2], high_weight=p[1], loglik=posterior-prior,
             logposterior=posterior, optimizer_score=-fit$value,
             convergence=fit$convergence, message=if (is.null(fit$message)) "" else fit$message,
             functions=count("function"), gradients=count("gradient"),
             weight_bound=hit(1), rate1_bound=hit(2), rate2_bound=hit(3), seconds=trial$seconds,
             observed_ge3=sum(d$n[d$TC>=3]), expected_ge3=predicted(3),
             observed_ge4=sum(d$n[d$TC>=4]), expected_ge4=predicted(4))
}

compare_objectives <- function(rows, d, fn, custom) {
  points <- unique(rbindlist(list(
    rows[, .(point="start", weight=init_weight, rate1=init_rate1, rate2=init_rate2)],
    rows[is.finite(final_weight), .(point="solution", weight=final_weight, rate1=final_rate1, rate2=final_rate2)],
    data.table(point="near_equal", weight=1, rate1=-4, rate2=-4+c(-1e-8,0,1e-8)),
    data.table(point="boundary", expand.grid(weight=c(-9,9), rate1=c(-9,0), rate2=c(-9,0)))
  )))
  points <- rbind(points, points[, .(point=paste0(point,"_swapped"), weight=-weight,
                                     rate1=rate2, rate2=rate1)])
  values <- lapply(seq_len(nrow(points)), function(i) {
    x <- unlist(points[i, .(weight,rate1,rate2)], use.names=FALSE)
    native_value <- fn(x)
    internal <- package$tcmml(x, d$TC, d$nT, d$n, Poisson=FALSE)
    current <- custom(x)
    data.table(native=native_value, tcmml=internal, custom=current,
               tcmml_delta=internal-native_value, custom_delta=current-native_value)
  })
  cbind(sample=d$sample[1], points, rbindlist(values))
}

audit_library <- function(prepared) {
  d <- prepared$data
  fn <- prepared$fn
  e <- custom_reference(d)
  stopifnot(identical(e$attempts[[1]]$fit, prepared$a$fit))
  starts <- lapply(e$attempts[-1], function(x) x$start)
  stopifnot(identical(starts[[1]], initial))
  fit_all <- function(control) lapply(starts, function(start) {
    timed(start, function() optim(start, fn, method="L-BFGS-B", lower=lower, upper=upper,
                                  hessian=TRUE, control=control))
  })
  c_fits <- fit_all(list())
  d_fits <- fit_all(tight)
  stopifnot(identical(c_fits[[1]]$fit, prepared$a$fit))
  # Single-start arms are the first trials of the corresponding grid.
  experiments <- list(A=list(prepared$a), B=d_fits[1], C=c_fits, D=d_fits, E=e$attempts)
  rows <- rbindlist(lapply(names(experiments), function(label) {
    trials <- experiments[[label]]
    rbindlist(lapply(seq_along(trials), function(i) {
      attempt_row(trials[[i]], label, if (label=="E") i-1L else i, d, fn)
    }))
  }))
  rows[, eligible := convergence==0 & is.finite(optimizer_score)]
  rows[, grid_winner := FALSE]
  rows[rows[eligible==TRUE & start_id>0, .I[which.max(optimizer_score)], by=experiment]$V1,
       grid_winner := TRUE]
  rows[, selected := FALSE]
  rows[rows[eligible==TRUE, .I[which.max(optimizer_score)], by=experiment]$V1, selected := TRUE]
  if (is.data.table(e$result)) {
    winner <- rows[experiment=="E" & selected==TRUE]
    stopifnot(identical(winner$pold,e$result$pold), identical(winner$pnew,e$result$pnew),
              identical(winner$high_weight,e$result$high_weight))
  }
  list(attempts=rows, objectives=compare_objectives(rows, d, fn, e$objective),
       gate=data.table(sample=d$sample[1], native_parity=TRUE,
                       production_gate=if (is.data.table(e$result)) "passed" else e$result))
}

summarize <- function(attempts, gates, saved) {
  summary <- attempts[, {
    best <- logposterior[selected]
    near <- if (length(best)) eligible & abs(logposterior-best)<=.01 else rep(FALSE,.N)
    .(attempts=.N, converged=sum(eligible), near_best=sum(near),
      near_pnew_span=if (any(near)) diff(range(pnew[near])) else NA_real_,
      near_pold_span=if (any(near)) diff(range(pold[near])) else NA_real_,
      near_weight_span=if (any(near)) diff(range(high_weight[near])) else NA_real_)
  }, by=.(sample,experiment)]
  winners <- attempts[selected==TRUE, .(sample,experiment,start_id,pold,pnew,high_weight,
                                          loglik,logposterior,observed_ge3,expected_ge3,
                                          observed_ge4,expected_ge4)]
  summary <- merge(summary, winners, by=c("sample","experiment"), all.x=TRUE)
  summary <- merge(summary, gates, by="sample")
  summary <- merge(summary, saved, by="sample")
  summary[, `:=`(delta_saved_pold=pold-saved_pold, delta_saved_pnew=pnew-saved_pnew,
                 delta_saved_weight=high_weight-saved_weight,
                 residual_ge3=observed_ge3-expected_ge3, residual_ge4=observed_ge4-expected_ge4)]
  summary
}

contrasts <- function(summary, attempts) {
  pairs <- list(controls_single=c("B","A"), starts_native=c("C","A"),
                starts_tight=c("D","B"), controls_multiple=c("D","C"),
                custom_grid=c("E","D"))
  rbindlist(lapply(names(pairs), function(label) {
    pair <- pairs[[label]]
    left <- summary[experiment==pair[1]]
    # E also admits the native candidate. Compare only the shared grid to D.
    if (label=="custom_grid") {
      left <- attempts[experiment=="E" & grid_winner==TRUE]
      left <- left[match(summary[experiment=="E",sample],sample)]
    }
    right <- summary[experiment==pair[2]]
    stopifnot(identical(left$sample,right$sample))
    data.table(sample=left$sample, comparison=label, difference=paste(pair,collapse="-"),
               delta_logposterior=left$logposterior-right$logposterior,
               delta_loglik=left$loglik-right$loglik,
               delta_pold=left$pold-right$pold, delta_pnew=left$pnew-right$pnew,
               delta_weight=left$high_weight-right$high_weight)
  }))
}

plot_audit <- function(summary, comparisons, objectives) {
  pdf(file.path(out,"diagnostics.pdf"), width=11, height=8.5)
  on.exit(dev.off())
  par(mfrow=c(2,2), mar=c(7,4,3,1))
  samples <- unique(summary$sample)
  labels <- sub("DMSO_", "", samples)
  colors <- c("#103d62","#c75620","#16836e","#82409f","#505050")
  show_series <- function(data, column, group, title, ylab) {
    series <- split(data[[column]],data[[group]])
    values <- do.call(cbind,series)
    if (!any(is.finite(values))) {
      plot.new()
      title(main=title, sub="No finite estimates")
      return()
    }
    matplot(values, type="p", pch=seq_along(series)+14, col=colors, xaxt="n",
            xlab="", ylab=ylab, main=title)
    axis(1, at=seq_along(samples), labels=labels, las=2, cex.axis=.75)
    legend("topright", legend=names(series), pch=seq_along(series)+14, col=colors,
           bty="n", cex=.72)
  }
  show_series(summary,"pnew","experiment","High conversion rate","pnew")
  show_series(summary,"pold","experiment","Background rate","pold")
  show_series(summary,"high_weight","experiment","High component weight","Probability")
  show_series(comparisons,"delta_logposterior","difference","Optimization effects","Log posterior difference")
  show_series(summary,"residual_ge3","experiment","At least three conversions","Observed minus predicted")
  show_series(summary,"residual_ge4","experiment","At least four conversions","Observed minus predicted")
  errors <- objectives[, .(tcmml=max(abs(tcmml_delta)),custom=max(abs(custom_delta))), by=sample]
  show_series(melt(errors,id.vars="sample"),"value","variable","Largest objective discrepancies","Absolute difference")
  show_series(summary,"near_pnew_span","experiment","Solutions within 0.01 of best","Range of pnew")
}

meta <- fread("config/samples.tsv",select=c("sample","day","replicate","tl"))
samples <- meta$sample
stopifnot(length(samples)==15L, !anyDuplicated(samples))
stopifnot(all(meta$tl==.75))
meta[,day := factor(paste0("d",pmax(day,0)),levels=c("d0","d1","d3","d5","d7"))]
meta[,replicate := factor(replicate)]
if (fixture) {
  set.seed(42)
  cb <- rbindlist(lapply(seq_along(samples), function(i) {
    nT <- sample(8:20, 2000, replace=TRUE)
    TC <- rbinom(length(nT), nT, ifelse(runif(length(nT)) < i/30, .055, .0015))
    gene <- if (mode %in% c("downstream","f100")) sprintf("G%03d",rep(1:40,each=50)) else "gene"
    data.table(sample=samples[i], XF=gene, nT, TC, n=1L)
  }))
  cb <- rbind(cb, cb[1, .(sample, XF="gene+other", nT, TC, n=100L)])
  # Optional isolated input for the independent installed-package fixture.
  if (length(args)==4L && args[4]=="export-fixture") {
    fwrite(cb,file.path(out,"fixture.csv.gz"))
  }
} else {
  # Check gzip's exit status before accepting any rows from a truncated stream.
  raw <- file.path(out,"cb.csv")
  status <- system2("gzip",c("-dc","work/upstream/results/cB/cB.csv.gz"),stdout=raw)
  stopifnot(status==0L)
  cb <- fread(raw,select=c("sample","XF","TC","nT","n"))
  unlink(raw)
}
genes <- gene_counts(cb,samples)
rm(cb)
invisible(gc())
libraries <- aggregate_reads(genes, samples)
if (!mode %in% c("downstream","f100")) rm(genes)
invisible(gc())
prepared <- lapply(libraries, prepare_library)
if (mode=="audit" || fixture) {
  results <- lapply(prepared, audit_library)
  combine <- function(field) rbindlist(lapply(results, `[[`, field))
  attempts <- combine("attempts")
  objectives <- combine("objectives")
  gates <- combine("gate")
  if (fixture && mode!="audit") {
    # Exercise the same serialized prior-attempt format as the server.
    history <- file.path(out,"attempts.tsv")
    fwrite(attempts,history,sep="\t",na="NA")
    attempts <- fread(history)
  }
} else {
  attempts <- fread(file.path(previous_dir,"attempts.tsv"))
}
if (fixture) {
  saved <- attempts[experiment=="E" & selected==TRUE,
                    .(sample,saved_pold=pold,saved_pnew=pnew,saved_weight=high_weight)]
} else {
  saved <- fread("results/multistart_qc.tsv")
  rates <- fread("results/mutation_rates.tsv")
  stopifnot(!anyDuplicated(saved$sample), !anyDuplicated(rates$sample),
            setequal(samples,saved$sample), setequal(samples,rates$sample))
  rates <- rates[match(saved$sample,rates$sample)]
  stopifnot(identical(saved$pold,rates$pold), identical(saved$pnew,rates$pnew))
  saved <- saved[, .(sample,saved_pold=pold,saved_pnew=pnew,saved_weight=high_weight,
                     saved_ge3=observed_ge3,saved_ge4=observed_ge4,
                     saved_expected_ge3=expected_ge3,saved_expected_ge4=expected_ge4)]
  observed <- rbindlist(lapply(libraries, function(d) {
    data.table(sample=d$sample[1], ge3=sum(d$n[d$TC>=3]), ge4=sum(d$n[d$TC>=4]))
  }))[match(saved$sample,sample)]
  stopifnot(all(observed$ge3==saved$saved_ge3), all(observed$ge4==saved$saved_ge4))
}
if (mode!="audit") {
  source(file.path(audit_dir,"factorial.R"))
  if (mode %in% c("downstream","f100")) source(file.path(audit_dir,"downstream.R"))
  if (mode=="f100") source(file.path(audit_dir,"f100.R"))
  if (fixture) source(file.path(audit_dir,"test_extension.R"))
} else {
  summary <- summarize(attempts,gates,saved)
  comparisons <- contrasts(summary,attempts)
  discrepancies <- objectives[, .(points=.N, nonfinite=sum(!is.finite(tcmml_delta) | !is.finite(custom_delta)),
                                  max_tcmml_delta=max(abs(tcmml_delta)),
                                  max_custom_delta=max(abs(custom_delta))), by=.(sample,point)]
  for (name in c("attempts","objectives","summary","comparisons","discrepancies")) {
    fwrite(get(name),file.path(out,paste0(name,".tsv")),sep="\t",na="NA")
  }
  plot_audit(summary, comparisons, objectives)
  if (fixture) source(file.path(audit_dir,"test.R"))
}

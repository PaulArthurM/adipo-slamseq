# Pinned EZbakR 9323b0a, global TC model only. Input is one sample.
fit_library <- function(d) {
  k <- d$TC
  t <- d$nT
  w <- as.numeric(d$n)
  stopifnot(all(k >= 0 & k <= t), all(w > 0), sum(w*k) > 0)
  original <- getFromNamespace("fit_tcmm", "EZbakR")(
    k, t, w, Poisson=FALSE, return_fit=TRUE)

  # Keep the high-rate component second on the logit scale.
  order_rates <- function(x) if (x[2] < x[3]) c(-x[1], x[3], x[2]) else x
  objective <- function(x, prior=TRUE) {
    z <- order_rates(x)
    p <- plogis(z)
    mix <- p[1]*dbinom(k,t,p[2]) + (1-p[1])*dbinom(k,t,p[3])
    penalty <- if (prior) sum(dnorm(z,c(0,-2.94,-6.5),c(1.7,.3,.5),log=TRUE)) else 0
    -sum(w*log(mix)) - penalty
  }
  # Refuse a different likelihood or different priors.
  stopifnot(abs(objective(original$par) - original$value) < 1e-4)
  grid <- expand.grid(weight=c(.005,.03,.2,.6), high=c(.01,.035,.08,.2),
                      low=c(.00025,.0008))
  starts <- rbind(c(0,-2,-6.5), qlogis(as.matrix(grid)))
  solve_one <- function(x) tryCatch(
    optim(unname(x), objective, method="L-BFGS-B", lower=rep(-9,3),
          upper=c(9,0,0), control=list(factr=1e4,ndeps=rep(1e-5,3),maxit=400)),
    error=function(e) list(convergence=1L,value=Inf))
  fits <- c(list(original), lapply(seq_len(nrow(starts)), function(i) solve_one(starts[i,])))
  scores <- vapply(fits, function(f)
    if (f$convergence == 0 && is.finite(f$value)) f$value else Inf, numeric(1))
  best <- fits[[which.min(scores)]]
  agreement <- sum(scores[-1] <= min(scores)+.01)
  if (agreement < 2 || min(scores) > original$value + 1e-5)
    stop("No reproducible optimum for ", d$sample[1])
  p <- plogis(order_rates(best$par))
  a <- plogis(order_rates(original$par))
  stopifnot(p[2] > p[3])
  expected <- function(j) sum(w*(p[1]*pbinom(j-1,t,p[2],lower.tail=FALSE) +
                                 (1-p[1])*pbinom(j-1,t,p[3],lower.tail=FALSE)))
  data.table(sample=d$sample[1], pold=p[3], pnew=p[2], high_weight=p[1],
             default_pold=a[3], default_pnew=a[2], default_weight=a[1],
             loglik_gain=objective(original$par,FALSE)-objective(best$par,FALSE),
             logposterior_gain=original$value-best$value, starts=nrow(starts),
             agreeing=agreement, observed_ge3=sum(w[k>=3]), expected_ge3=expected(3),
             observed_ge4=sum(w[k>=4]), expected_ge4=expected(4))
}

fit_libraries <- function(cb) {
  dist <- cb[, .(n=sum(as.numeric(n))), by=.(sample,nT,TC)]
  setorder(dist,sample,nT,TC)
  rbindlist(lapply(split(dist,by="sample"),fit_library))
}

# EstimateFractions always calls EstimateMutRates. Give a local copy of
# the method a TC-only provider. No installed code or namespace is modified.
estimate_corrected <- function(obj, audit) {
  stopifnot(!anyDuplicated(audit$sample), setequal(obj$cB$sample,audit$sample))
  method <- getFromNamespace("EstimateFractions.EZbakRData","EZbakR")
  provide <- function(obj, populations, ...) {
    stopifnot(identical(populations,"TC"))
    # The standard method drops the unused optimizer params before joining.
    obj$mutation_rates <- list(TC=audit[,.(sample,pold,pnew,params=NA_real_)])
    class(obj) <- unique(c("EZbakRMutrates",class(obj)))
    obj
  }
  environment(method) <- list2env(list(EstimateMutRates=provide),parent=environment(method))
  ans <- method(obj,features="XF",filter_cols="XF",mutrate_populations="TC",
                remove_multi_features=TRUE,pold_from_nolabel=FALSE,
                strategy="standard",EBayes=TRUE)
  used <- ans$mutation_rates[["TC"]]
  idx <- match(audit$sample,used$sample)
  stopifnot(identical(used$pnew[idx],audit$pnew),identical(used$pold[idx],audit$pold))
  ans
}

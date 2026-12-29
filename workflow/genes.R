source("workflow/common.R")
source("workflow/native_kinetics.R")
build <- load_verified_ezbakr("work/R-native", "9323b0a7fd82c02e030a464ae4b8997b97ac2531")
cb <- read_masked_counts(commandArgs(TRUE)[1],tempdir(),meta$sample)
write_table(cb[, .(reads=sum(n), informative_T=sum(n*nT), conversion=sum(n*TC)/sum(n*nT)),
               by=sample],"library_qc")
counts <- count_matrix(cb,"XF")
write_table(as.data.table(counts,keep.rownames="XF"),"counts")
fit <- native_kinetics(cb,meta)
write_table(fit$rates,"mutation_rates")
write_table(fit$dropout,"dropout")
write_table(fit$raw_fractions,"fractions")
write_table(fit$adjusted_fractions,"fractions_adjusted")
k <- fit$raw_kinetics
write_table(k,"kinetics")
write_table(fit$adjusted_kinetics,"kinetics_adjusted")
qc <- merge(cb[,.(n=sum(as.numeric(n))),by=.(sample,nT,TC)],fit$rates,by="sample")
qc[,expected:=n*(high_weight*nT*pnew+(1-high_weight)*nT*pold)]
tail_count <- function(threshold) {
  qc$n*(qc$high_weight*pbinom(threshold-1,qc$nT,qc$pnew,lower.tail=FALSE) +
        (1-qc$high_weight)*pbinom(threshold-1,qc$nT,qc$pold,lower.tail=FALSE))
}
qc[, `:=`(predicted_ge3=tail_count(3),predicted_ge4=tail_count(4))]
write_table(qc[,.(observed_TC=sum(n*TC),expected_TC=sum(expected),
                  observed_ge3=sum(n[TC>=3]),expected_ge3=sum(predicted_ge3),
                  observed_ge4=sum(n[TC>=4]),expected_ge4=sum(predicted_ge4),
                  separation=pnew[1]-pold[1],high_weight=high_weight[1],
                  at_bound=any(pold<=plogis(-9) | pnew>=.5 | high_weight<=plogis(-9) |
                               high_weight>=plogis(9))),by=sample],"calibration_qc")
revision <- suppressWarnings(system2("git",c("rev-parse","HEAD"),stdout=TRUE,stderr=FALSE))
if (length(revision)!=1L) revision <- "unavailable"
write_table(rbind(build,data.table(field=c("git_revision","mask_bases_each_end","pulse_hours",
                                         "fraction_model","dropout_passes","stability_input",
                                         "gene_sample_rows","timestamp_utc"),
                                  value=c(revision,"10","0.75","standard EB Poisson","1",
                                          "kinetics.tsv",nrow(k),format(Sys.time(),tz="UTC",usetz=TRUE)))),
            "provenance")

# Match the existing stability model's per-library eligibility criteria.
support <- k[, .(genes=.N, supported=sum(n >= cfg$min_reads & is.finite(log_kdeg) &
               is.finite(se_log_kdeg) & se_log_kdeg>0 & is.finite(ci_upper_thalf) &
               ci_lower_thalf>0, na.rm=TRUE)), by=.(sample,XF)]
by_day <- merge(support,meta[,.(sample,day)],by="sample")[,
          .(replicates=sum(supported>0)), by=.(XF,day)]
eligible <- by_day[,.(ok=.N==5 && all(replicates>=2)),by=XF]
write_table(support[,.(genes=sum(genes),supported=sum(supported),
                        eligible_all_days=sum(eligible$ok)),by=sample],"kinetic_support")

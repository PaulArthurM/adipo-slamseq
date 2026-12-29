# Installed EZbakR validation against F100

This standalone task starts from the completed masked cB and reviewed F100
tables. It never invokes the production launcher or Snakemake. Run from
the repository root on the configured Linux server, one job at a time.
Use a Pixi version supporting the repository lock. The installer uses
Pixi's Git to apply the diff inside the extracted source, with parent
repository discovery disabled. Allow temporary space for the uncompressed
cB and R tables.

```bash
pixi install --locked
pixi run test
pixi run validate-patched-ezbakr --test
pixi run validate-patched-ezbakr
git diff --check
```

Both modes use `work/EZbakR.tar.gz`. The synthetic mode can also receive
that archive on stdin if the local file is absent. It generates an
independent 15-library, 40-gene reference with the existing audit in a
separate process, including the synthetic masked cB. Only the fixture
generator uses the historical investigation. The candidate process is
identical in both modes. The synthetic run publishes no study results.

The study run reads `work/upstream/results/cB/cB.csv.gz`, the staged
configuration, `work/parameters.tsv`, the sample manifest and the
completed `results/qc/calibration_audit/f100/` tables. It reuses the
reviewed symbol-to-XF mapping in `hallmark_genes.tsv.gz`. No new gene
sets, original Figure 1 files or historical comparison data are needed.
The process is single-threaded and requires an effective cgroup v2
ceiling at or below half of host RAM and 480 GB.

## Build and native estimator

The [one-line diff](../../../workflow/ezbakr-factr.diff) adds
`control = list(factr = 1e4)` to the joint two-rate optimizer at the
[pinned revision](https://github.com/isaacvock/EZbakR/blob/9323b0a7fd82c02e030a464ae4b8997b97ac2531/R/Fractions.R#L2570-L2572).
The [installer](../../../workflow/ezbakr_build.py) checks the configured
revision and SHA-256 hashes of the archive, original source, patch and
patched source. It extracts a new copy and installs it in a disposable
library. The R process checks the loaded namespace path, version and
installed joint fitter body against that verified source. Local archive
installs have no Git remote SHA. The verified archive and build stamp
identify the revision. The path in `build.tsv` records where the package
was loaded during validation. The temporary library is removed on exit.

The [native fit](../../../workflow/native_kinetics.R) uses the same
unique-exonic filtered counts and public `EZbakR::EstimateFractions()`
with XF, TC, standard strategy, `Poisson=TRUE` and empirical Bayes.
The package fits the mutation rates internally using its binomial
mixture. The Poisson setting applies to fraction estimation. Ordering
counts by sample, nT and TC matches F100's aggregation order. Metadata
is sorted by sample before fitting because the pinned package keys its
rate columns separately from its parameter list. The audit verifies
each parameter pair against the returned sample rates before computing
the high-conversion weight.

Raw kinetics use standard steady-state estimation. The normalization
call operates once on the original fraction object. The audit checks
the absence of prior dropout metadata, the returned sample correction
and the single-pass transformation of fractions and bounds. All four
exports retain original assigned reads as `n_raw` alongside EZbakR's
possibly adjusted `n`. The stability replay uses raw kinetics and the
unchanged production model. Adjusted support is descriptive.

## Review

Results are written under `results/qc/patched_ezbakr/` only on success.
Failed study runs preserve completed tables in a new `failed-*`
subdirectory, excluding temporary raw counts and package files.
Start with these files:

- `build.tsv`, `validation.tsv`, `mutation_rates.tsv` and `dropout.tsv`.
  The validation summary reports row counts, maximum absolute differences
  and mismatch counts by field. A successful run has zero mismatches.
- `support_summary.tsv`, `eligibility_summary.tsv`, `stability_summary.tsv`
  and `omnibus_summary.tsv` cover support, matched pairs, calls and
  five-day significance. The comparison tests the actual XF keys and
  per-gene outcomes, including significance and direction, before
  summarizing them.
- `hallmark_medians.tsv`, `hallmark_series.tsv`, `hallmark_interaction.tsv`
  and `adipoq.tsv` give the pathway and individual estimates for raw
  and adjusted kinetics. The three shared genes remain in both sets.
- `raw_fractions.tsv.gz`, `adjusted_fractions.tsv.gz`,
  `raw_kinetics.tsv.gz` and `adjusted_kinetics.tsv.gz` retain all
  candidate gene-level estimates. On failure, retrieve the corresponding
  `*_differences.tsv` or `*_keys.tsv` alongside the summary.

Numeric agreement with F100 uses absolute tolerance 1e-10 for rates and
mixture weights. Other continuous fields use 1e-8 plus 1e-6 times
the absolute reference value. Keys, counts, missingness, infinities,
zero interval bounds, eligibility, effect directions, significance
and calls must agree. The study checks 297,153 observations and 11
adjusted Adipoq zero lower bounds. These checks use the reviewed F100
results, never the old multistart columns. Production activation and
fresh FASTQ processing are separate steps.

## Biological concordance of the preserved native run

From the repository root on Linux, with the original masked cB, pinned
archive, reviewed F100 tables and preserved diagnostics in place, run

```bash
pixi run validate-patched-ezbakr --concordance results/qc/patched_ezbakr/failed-0ajiw6bc/
```

The command reads the preserved native tables and performs one independent
native fit in a fresh verified library. It does not rerun the calibration
experiments, rebuild the cB or edit either input directory. If a systemd
scope is required, the shared launcher restarts the invoking script with
its original arguments and verifies the effective memory ceiling again.

The printed path identifies a new `results/qc/patched_ezbakr/concordance-*.tar.gz`.
Retrieve that single archive. It contains compact TSV reports, not full
gene-level kinetics, input reads or package files.

- `strict_validation.tsv` is the original report copied byte for byte.
  The strict checks and their outcome are separate from the descriptive
  review. `strict_build.tsv` and `build.tsv` identify the two installations.
- `repeat_summary.tsv` compares every saved native rate, dropout,
  fraction and kinetic field to the repeat by key at the same TSV
  precision. A zero `different` count means exact agreement of exported
  values. A nonzero count is reported even for very small differences.
- `signed_differences.tsv` and `bias_summary.tsv` describe native minus
  F100 fraction and natural-log degradation differences by library and
  across library medians. Consistent signs suggest a systematic shift
  for review. These are descriptive summaries without new tests.
- `membership_changes.tsv`, `eligibility_changes.tsv` and
  `eligibility_summary.tsv` identify missing and gained keys, support
  changes and matched-pair counts. Gained and lost are relative to F100.
  A stable total can conceal exchanges of individual genes.
- `stability_summary.tsv`, `stability_changes.tsv`, `omnibus_summary.tsv`
  and `omnibus_changes.tsv` use the production model on preserved raw
  native kinetics. Each branch retains its own eligible test family.
  Call changes and reversals use shared XF and day keys. A significant
  reversal requires opposite signs and BH FDR below the configured
  threshold in both fits. Positive log2 half-life changes indicate
  apparent stabilization. The changes table includes significant
  direction changes in either fit, changed calls and pair counts.
- `hallmark_medians.tsv`, `hallmark_trajectories.tsv`,
  `hallmark_series.tsv`, `hallmark_interaction.tsv` and `adipoq.tsv`
  compare raw and adjusted estimates. Medians use shared finite rates
  inside the fixed F100 sets, without the stability eligibility filter.
  The interaction reports the shared-set F100 estimate alongside the
  original F100 result. Adipoq retains zero and infinite interval bounds.

For a disposable regression check, `pixi run validate-patched-ezbakr --test --concordance`
uses the existing synthetic fixture and simulates exchanged genes and a
significant reversal in the temporary reference only. It checks the
archive and removes the fixture on exit.

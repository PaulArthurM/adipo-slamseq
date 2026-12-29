# Isolated mutation calibration audit

Run from the repository root on the configured Linux server with the existing
locked environment and completed masked run. Use one invocation at a time.

```bash
pixi run calibration-audit
```

The task reads the existing cB, staged configuration, EZbakR archive and
installation, `results/multistart_qc.tsv` and `results/mutation_rates.tsv`.
It checks the 10-base mask, 15 DMSO IDs, archive hash, installation stamp,
installed function bodies and agreement of the two saved rate tables.
Observed tail counts must match the saved calibration. The staged mask
and tail checks cannot prove the provenance of a substituted cB.

The process uses one thread and requires a cgroup v2 ceiling at or below
the smaller of 480 GB and half of host RAM. It requests a user systemd
scope if needed. No Snakemake jobs run. Allow free space for one decompressed
cB under `results/qc/calibration_audit/`. The temporary copy is removed
after reading. A successful run replaces the audit files in that directory.

## Synthetic check

With the verified archive at `work/EZbakR.tar.gz`, run

```bash
pixi run python analysis/sensitivity/calibration_audit/run.py --test
```

Without that archive, stream it into the test. The launcher checks its
SHA-256 before parsing any code. The fixture uses the source definitions
directly and requires Python with PyYAML and R with data.table.

```bash
curl -fsSL https://codeload.github.com/isaacvock/EZbakR/tar.gz/9323b0a7fd82c02e030a464ae4b8997b97ac2531 | python3 analysis/sensitivity/calibration_audit/run.py --test
```

The fixture generates 15 small libraries, exercises the full comparison and
checks the output files in a disposable directory. It does not publish test
results or load the installed EZbakR package.

## Experimental design

The audit applies the production unique-exonic XF filter and aggregates read
multiplicities once by sample, nT and TC. Every arm uses those same counts.
The model is a two-component binomial mixture. The three logits represent
the first component's weight and the two conversion rates. Bounds are
[-9,9], [-9,0], [-9,0]. Normal priors on the weight, higher and lower rate
logits have means (0, -2.94, -6.5) and SDs (1.7, 0.3, 0.5). The objective
is the negative read-weighted log likelihood plus the negative log prior,
with one prior contribution per library. Scores are unscaled.

The audit captures the exact joint objective closure from a local copy of
the verified fitter. It replaces only the expected optimizer call with a
return of the closure and settings. A must match the complete unmodified
native fit exactly for every library before other experiments run.

| Arm | Starts | Objective | L-BFGS-B controls |
|---|---|---|---|
| A | Native (0, -2, -6.5) | Pinned joint | R defaults |
| B | Native | Pinned joint | Tight |
| C | Native + 32 grid points | Pinned joint | R defaults |
| D | Native + 32 grid points | Pinned joint | Tight |
| E | Native candidate + the same 33 starts | Native candidate, then production custom | Native default, then tight |

Tight controls use `factr=1e4`, `ndeps=1e-5` for all three parameters and
`maxit=400`. A–D request a Hessian. E requests it only for the native
candidate. The grid crosses weight (.005, .03, .2, .6), higher rate
(.01, .035, .08, .2) and lower rate (.00025, .0008), converted to logits.
B reuses D's first attempt. C repeats A as a check. E runs the production
function with local recording hooks and retains its selection gate.

The first component's weight is complemented when its rate is lower.
Exactly tied rates have no identifiable high-component weight. The audit
reports it as missing. Log posterior uses the pinned objective at each
solution. Log likelihood subtracts the same log prior. Predicted tails
sum binomial tail probabilities weighted by reads and mixture proportions.

## Files to retrieve

Start with `summary.tsv`, `comparisons.tsv`, `discrepancies.tsv`,
`diagnostics.pdf` and `revision.txt`. Retrieve `attempts.tsv` and
`objectives.tsv` for individual cases. All files are small tabular or
graphical summaries.

- **summary.tsv** gives one row per library and arm. Check the production
  gate, convergence, saved-rate differences, observed minus predicted
  tail counts and parameter spans among eligible fits within 0.01 log
  posterior units of the winner. A failed gate leaves the best candidate
  visible for diagnosis. Missing winners indicate no eligible solution.
- **comparisons.tsv** reports signed differences. B−A and D−C isolate
  controls. C−A and D−B isolate starts. E−D uses E's best custom grid
  result, excluding its extra native candidate. A positive log posterior
  difference favors the first arm. The E comparison also differs in Hessian
  reporting, which occurs after optimization.
- **attempts.tsv** records every arm and start, including errors. E start
  zero is its native candidate. Initial and final parameters are logits.
  Selection uses the highest finite optimizer score with convergence zero.
  The reported counts are R's optimizer counts, excluding finite-difference
  and Hessian evaluations. Times are elapsed seconds per call and include
  any requested Hessian. B and D share the first timing.
- **objectives.tsv** compares negative log posteriors at every distinct
  start and finite solution, swapped components, equal and near-equal rates
  and all eight corners. Deltas subtract the specialized pinned objective.
  **discrepancies.tsv** summarizes maximum absolute differences and
  nonfinite counts by library and point type.
- **diagnostics.pdf** plots selected rates, weights, optimization effects,
  tail residuals, numerical discrepancies and near-best variation.

Review failed fits and boundary hits before interpreting gains. A large
gain from B alone implicates optimizer controls. A gain from D over B
supports retaining multiple starts under tight controls. A small score
gap with distinct rates warrants further investigation. Agreement of
objectives supports simplifying the likelihood but cannot establish
that a single start is adequate. No biological benchmarks enter selection.

## Factorial extension and downstream validation

Use the existing successful audit in the same checkout. Run sequentially
from the repository root with a Pixi version supporting the current lock.

```bash
pixi install --locked
pixi run calibration-audit --factorial
pixi run calibration-audit --downstream
```

The two commands preserve the original audit files. Both check the
previous revision, archive and calibration hashes. Each reads the masked
cB once and uses the same resource controls as the original audit. The
factorial run requires the original `attempts.tsv` and `revision.txt`.
The downstream run additionally requires `factorial.tsv` and the saved raw
`results/fractions.tsv` and `results/kinetics.tsv`. No preprocessing,
alignment, model fitting for stability contrasts or plotting is scheduled.

To test both extensions without sequencing data, use the archive in
`work/EZbakR.tar.gz` and run

```bash
pixi run calibration-audit --test --factorial
pixi run calibration-audit --test --downstream
```

The downstream fixture loads the verified source in memory and uses the
installed R dependencies. Both fixtures generate their own prior attempts
in scratch space. Neither publishes estimates.

### Interpreting the factorial

The digits in `Fxyz` indicate whether each of `factr`, `ndeps` and
`maxit` uses its tight value (1) or default (0). The three single-control
tests are F100, F010 and F001. F000 repeats A and F111 repeats B.
All eight fits use the native start, exact joint closure, original priors
and bounds, binomial calibration and Hessian. The audit checks F000 against
the unmodified native fit and both endpoints against the earlier A and B
parameters, optimizer counts and scores.

For each library, the reference is the highest pinned log posterior after
rescoring every converged finite solution from the previous audit. Stored
scores must agree within 0.0001. The reference stays fixed even if a new
fit improves it. Negative `delta_logposterior` means a worse fit. The
original multistart calibration remains an independent comparison in the
`delta_saved_*` columns. The `delta_B_*` columns compare directly to F111.

Retrieve `factorial_summary.tsv` and `factorial.tsv`. The first reports
coverage, worst signed gap, maximum absolute rate, weight and tail
differences, boundary hits and evaluation counts for each setting. The
second contains all 120 fits, including convergence messages, actual and
expected counts for ≥3 and ≥4 conversions and the prior winning arm.

The audit reports two numerical screens. `within_001` uses the existing
0.01 agreement window. `within_1e5` uses the existing 0.00001 loss
tolerance. Both require convergence and an identifiable high-rate weight.
`as_good_as_B` means the score is at most 0.00001 below B. The printed
minimum is the fewest changes satisfying the stricter screen and the B
comparison in all 15 libraries. These are objective checks. Inspect
rate, weight and tail differences before judging calibration equivalence.
No parameter is selected using biological outcomes.

### Interpreting the downstream comparison

The two branches use the same gene-level masked counts, 0.75 h pulse,
production rate provider, native empirical Bayes fraction estimation
and standard steady-state kinetics. Only the supplied rates differ.
The production branch uses the saved multistart rates. B uses F111.
Each branch computes raw estimates and applies dropout normalization
once to the original fraction object. The audit verifies the single-pass
fraction transformation and the sample-specific dropout metadata.
The reconstructed raw production tables must match the saved exports
by sample and XF, including read support, missingness, zeros and infinite
values, with numeric agreement at R `all.equal` tolerance 1e-6.

Retrieve `downstream_summary.tsv`, `downstream_dropout.tsv`,
`parity_fractions.tsv` and `parity_kinetics.tsv` first. The four
`downstream_{raw,adjusted}_{fractions,kinetics}.tsv.gz` files contain
gene-level values and signed B minus production differences for every
numeric output. These include the fraction, its logit SE and interval,
apparent degradation in inverse hours, half-life in hours, log-rate SE
and both kinetic intervals. The summary reports median, 95th percentile
and maximum absolute differences among finite pairs, maximum relative
difference excluding zero reference values and the largest absolute
change's sample and gene. Missing and infinite values remain explicit,
with their transitions counted separately. A zero lower rate bound can
correspond to an infinite upper half-life bound. Adjusted read support
can differ because dropout normalization also changes `n`.

## F100 final comparison

Run from the repository root after the completed factorial audit. Keep the
original `attempts.tsv`, `revision.txt`, `factorial.tsv`, production rate,
fraction, kinetic and stability tables, staged configuration, parameters
and M25 GTF in place. Supply the original local
`reference/figure1/historical/genes.tsv` separately if absent. Its SHA-256
is `707012d89490560028e2c9c2a2576d0a4d5ea808870dcac0b3e93090c31a6e3e`.
Keep this restricted input outside Git.

```bash
pixi install --locked
pixi run Rscript --vanilla analysis/sensitivity/calibration_audit/test_eligibility.R
pixi run calibration-audit --test --f100
pixi run calibration-audit --f100
```

The fixture uses 40 synthetic genes and 15 libraries. It runs the
stability replay when limma is installed. The server run requires limma.
Only the server run publishes files, under
`results/qc/calibration_audit/f100/`. The earlier F111 output stays in
the parent directory. The candidate comes directly from the saved F100 rows.
The audit checks all 15 starts and controls, convergence, the strict
objective screen, component ordering and the score on the current counts.
No grid search, alignment or preprocessing runs in this comparison.

The audit prints and saves `eligibility_check.tsv` with one row for each
day and branch. The counts must agree exactly for all eight raw baseline
comparisons. A mismatch also produces `eligibility_discrepancies.tsv`
with the affected XF identifiers, model and support pair counts, and
tested and eligible flags. An empty discrepancy table indicates a
summary-only inconsistency. If the server run fails, completed tables
are retained in a new `f100/failed-*` directory printed on stderr.
Existing successful outputs are preserved. The decompressed cB and
temporary R files are excluded.

The existing downstream checks apply to the reconstructed production branch.
The comparison allows numerical differences between F100 and production.
The original raw stability results must also reproduce within R
`all.equal` tolerance 1e-6, including the calls. The audit evaluates the
kinetics section of `workflow/models.R` in memory with local table input
and output functions. It runs the paired raw and reference-centered
models and the five-day omnibus model. The paired effects are log2
half-life changes, so positive values indicate apparent stabilization.
The upper half-life interval can change from finite to infinite when
the lower degradation bound reaches zero. Such a transition can change
support even when the point estimate barely moves.

**Retrieve these files first**

- `calibration.tsv`, `downstream_summary.tsv`, `downstream_dropout.tsv`
  and `parity_*.tsv` give the rates, numerical differences, boundary
  transitions and production reconstruction checks. Signed differences
  are F100 minus production. The four compressed downstream tables
  retain individual raw and adjusted estimates and uncertainty.
- `support_summary.tsv` counts sample-level gains and losses and their
  overlap with zero and infinite bound changes. `eligibility_summary.tsv`
  counts genes with at least two matched usable pairs per comparison,
  including day 3 versus day 1. `five_days` requires at least two usable
  observations at each stage. `all_15` is the complete reference set.
  The adjusted checks use adjusted read support and are descriptive.
  `support.tsv.gz` and `eligibility.tsv.gz` retain the gene-level flags.
- `hallmark_eligibility.tsv`, `hallmark_medians.tsv`, `hallmark_series.tsv`,
  `hallmark_interaction.tsv` and `adipoq.tsv` give fixed-set coverage,
  sample medians, individual matched ratios, geometric fold changes,
  exploratory two-sided t tests and intervals on log2 changes (df=2),
  and all 15 Adipoq estimates per branch and stage. The complete
  181 and 127 sets include the three shared genes. The audit requires
  one versioned M25 gene per symbol with all 15 observations. It does
  not screen the medians by kinetic eligibility. `hallmark_genes.tsv.gz`
  contains the individual rates.
- `stability_summary.tsv`, `stability_calls.tsv` and
  `stability_overall_summary.tsv` distinguish changes in tested genes,
  direction, BH significance and thresholded calls. Gains and losses of
  significance count genes tested in both branches. The production call
  also requires a 1.5-fold change. The compressed stability tables give
  gene-level results. Only the four baseline contrasts have paired
  production tests. Day 3 versus day 1 has a support check and the
  separate Hallmark interaction.

### Proposed source patch for review only

The pinned EZbakR commit `9323b0a7fd82c02e030a464ae4b8997b97ac2531`
has one joint-rate optimizer call in `R/Fractions.R` at lines 2570–2572.
The minimal change is one argument to that call:

```diff
     fit <- stats::optim(par = init, fn = fn_3d,
                         hessian = TRUE,
+                        control = list(factr = 1e4),
                         method = "L-BFGS-B", lower = lower_bound, upper = upper_bound)
```

The unmodified file has SHA-256
`9161e641cc5c9c12b89f9a2493f9fb089d3a36817aff96e45b6ef2733d934ae6`.
The proposed bytes have SHA-256
`4c684f5940554e00a8e5bbb06ae2e1c6445555f6935bc1488ab1aa4f65da2d15`.
The modified hash was calculated in memory. No patch has been applied.
This changes the stopping tolerance for **all joint two-rate fits** in
that package build. It leaves the fixed-background and known-rate
branches alone. It does not change the likelihood, priors, bounds,
initialization, derivative steps or iteration limit.

If approved, retain the verified original archive and installation.
Apply a tracked, context-checked patch to a fresh extracted copy,
require exactly one match and verify both file hashes. Install the
candidate into a separate R library, with a stamp covering the archive,
patch and lock hashes. Use that library only for the candidate gene
analysis. Call native `EstimateFractions()` on the same prefiltered
counts with the production EB arguments. The method already estimates
mutation rates internally. Confirm the resulting rates against F100
and validate the downstream tables before switching production. Keep
the unpatched library for the independent multistart and masking checks.
Preserve the existing calibration audit's private-function guards
against the unmodified package. The future production path would need
to handle the existing multistart QC output contract explicitly.

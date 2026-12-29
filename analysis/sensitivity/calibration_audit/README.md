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

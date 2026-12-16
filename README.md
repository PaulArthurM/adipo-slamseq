# adipo-slamseq

Apparent RNA turnover, total exonic abundance and native 3′ terminal-feature usage during differentiation of mouse 3T3-L1 cells. This Linux workflow analyzes 15 DMSO libraries from three matched differentiation series. It uses local FASTQs first, including the three day 5 libraries absent from the public run list.

## Run on the server

Use a writable project directory without spaces, Linux x86-64, Pixi and cgroup v2. Keep the original FASTQs outside this checkout. The public project contains no absolute laboratory paths.

```bash
export FASTQ_ROOT=/path/to/fastq_by_sample
pixi install --locked
pixi run check
pixi run all
```

- `check` validates the manifest and first record in each local FASTQ. Confirm that it lists all 15 intended files. An SRR in place of a path means an ENA download is planned. An existing empty folder, multiple lanes, an apparent read 2 or absent day 5 file stops the workflow. Combine confirmed single-end lanes in a separate input tree if necessary.
- `download` prepares inputs, GENCODE M25, upstream source and R packages. `preprocess` also runs fastq2EZbakR. `all` also fits the statistical models and generates the report. Each task can be launched directly. The first run requires network access to GENCODE, GitHub, Bioconductor and Conda channels, plus ENA if applicable.
- Use one invocation at a time. For interrupted runs, run the same command again. Start with a fresh working directory if changing the reference, library contents, upstream code or study design. Snakemake can reuse an existing index, and symlinked source timestamps can predate outputs.
- Keep at least several hundred GB free for reads, BAMs, indices, tracks and intermediate files. Monitor available disk during the first run. Never commit work, results, inputs or local configuration.

## Resource safety

The launcher requires an effective cgroup v2 memory limit of at most **600,000,000,000 bytes** across the workload. Otherwise it requests a user systemd scope and verifies the limit again before staging data. It stops if enforcement is unavailable. This covers the analysis process tree, not unrelated processes on the host. On a headless server without a user manager ask the administrator for a delegated cgroup with this limit. Do not run the underlying Snakefiles directly for production.

Defaults are 96 threads across jobs, four simultaneous STAR tasks with 16 threads each and a 540,000 MB Snakemake scheduling budget. The scheduler's per-job figures are estimates. Reduce concurrency in config/pipeline.yaml if required. No cluster scheduler is used.

## Samples and provenance

[Study](https://doi.org/10.1093/nar/gkac027) · [GSE167221](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167221) · [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA703953) · [GENCODE M25](https://www.gencodegenes.org/mouse/release_M25.html)

The curated [manifest](config/samples.tsv) maps each library to an input directory, block A/B/C, biological day and pulse length in hours. The label d0 is the published **day −2**, stored under DMSO_d2_A/B/C. It is a labeled baseline. Days 1, 3, 5 and 7 use matching folders. Day 5 requires local PRCH319, PRCH329 and PRCH339. All samples use a 0.75 h pulse. Matching is a study-design choice confirmed by the investigator. GEO alone does not document matching.

The 12 public runs have ENA MD5 checksums. Local files may have been recompressed and are recorded with SHA-256 in work/inputs.tsv. Local identity relies on the supplied directory mapping. No downloaded processed counts are mixed into the study.

Pixi locks Snakemake, Conda and the downstream analysis environment. The launcher verifies the pinned upstream source archives, GenomeInfoDbData and compressed references. Snakemake resolves upstream rule-specific Conda environments from the pinned workflow and versioned wrappers. Their transitive dependencies are not frozen by pixi.lock. Keep work/upstream/config/config.yaml, work/inputs.tsv, results/session.txt and the commit ID with the run. The inputs log contains private paths.

## Analysis and interpretation

1. [fastq2EZbakR](https://github.com/isaacvock/fastq2EZbakR/tree/3e5dea7aa76641c7dfa62243b70981d93330c836) runs fastp, STAR, feature assignment, T>C counting and pooled anomaly masking without unlabeled controls. QuantSeq FWD SE50, no UMI, base quality Q30 (minqual 62), zero mutation end exclusion. Inspect MultiQC, mapping, poly(A) carryover, positional artifacts and tracks under work/upstream/results before interpreting effects.
2. For unique exonic gene assignments (XF), [EZbakR](https://isaacvock.github.io/EZbakR/) estimates background and induced rates, fraction new and standard kinetics. Inspect diagnostics.tsv, fractions.tsv and kinetics.tsv. Weak separation and boundary estimates require caution. Standard kinetics assumes approximate steady state **during each pulse**. Acute transcriptional changes and dilution by cell division can mimic altered stability. There is no pulse-start abundance reference for independent non-steady-state estimation.
3. DESeq2 fits total exonic counts with replicate and categorical day. limma fits log2 apparent degradation rates with the same design. It uses inverse variance weights combining squared EZbakR log2-scale SEs and a nonnegative gene-specific residual variance estimate after subtracting mean measurement variance. This is an approximate downstream model. Genes require at least two usable estimates per stage, 30 reads per estimate, finite positive SE and bounded half-life intervals. Check stability_support.tsv for selection bias. The primary contrast is day 7 vs baseline, with days 1, 3 and 5 secondary. BH adjustment is separate per contrast. Overall tests use a DESeq2 LRT and limma moderated F test. Negative log2 rate changes imply apparent stabilization. Calls require FDR <0.05 and ≥1.5-fold change.
4. Native annotation mode uses fastq2EZbakR's own 3UTR records and threepUTR assignments. With standard M25 exon records this represents terminal exons. Identical gene/strand/coordinate assignments collapse. Unresolved overlaps are excluded. This limits tandem APA resolution and favors distinguishable terminal exons. No custom cleavage sites are called. Require 10 reads in at least three libraries and two distinct termini per gene. DEXSeq compares sample + exon + replicate:exon + day:exon against the model without day:exon. Feature BH values are omnibus. Paired mean differences relative to baseline are descriptive, restricted to supported features in the denominator. Candidates require two pairs, absolute change ≥0.10 and usage ≥0.05 in at least one sample. Inspect apa_qc.tsv, apa_features.tsv and terminal_counts.tsv before describing putative APA. Alternative splicing or internal priming may explain a signal.
5. Open results/report.html alongside overview.svg. `integrated.tsv` is a gene × comparison × terminal-feature table. Missing values indicate untested endpoints. Gene statistics repeat across features. Use the individual tables for gene counts. The overlap does not establish causation.

## Testing

```bash
pixi run test
pixi run smoke
```

The first checks sample selection and input safety. The second downloads pinned source packages in a disposable directory, generates a synthetic cB and GTF, runs all downstream models and checks recovery of injected effects. It does not align real reads. Tests and input inspection are lightweight and do not launch the production dataset.

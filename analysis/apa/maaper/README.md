# MAAPER pilot · DMSO day 3 versus day 1

This exploratory analysis uses total QuantSeq FWD SLAM-seq genomic reads from mouse 3T3-L1 cells. The three A/B/C differentiation series are assumed matched from the study design. Library order is D1 A/B/C then D3 A/B/C. The primary endpoint is D3 minus D1 distal mixture usage in a two-site tandem 3′ UTR. The production workflow has its own targets and environment.

## Linux execution

Run from the repository root with Pixi supporting lock format 7 (checked with 0.87.0), a user systemd session and cgroup v2. Use one invocation at a time. Set TMPDIR to existing scratch storage if needed. The pilot expects six existing genomic STAR BAMs under work/upstream/results/align and the uncompressed GRCm38 primary FASTA and GENCODE M25 GTF under work/refs. It checks the compressed reference archives against the production manifest when available. It uses the existing files directly. Initial installation and reference retrieval require network access.

```sh
pixi run --locked maaper-test
pixi run --locked maaper-check
pixi run --locked maaper-pilot --dry-run
pixi run --locked maaper-pilot
pixi run --locked maaper-pilot --dry-run
pixi run --locked maaper-qc
pixi run --locked maaper-figure
```

The test installs the verified package in a temporary library, builds disposable BAMs and synthetic native objects, and runs a small MAAPER fit. A temporary synthetic PNG can be retained by setting MAAPER_TEST_FIGURE to an absolute output path. The check validates the study design, inputs, NH availability, software and GFF import. The pilot performs the full DAG. The second dry run should report no work. The QC target updates the summaries and tables from the fit. The figure target consumes existing tables and QC only. Use the full pilot or QC target after changing reporting thresholds.

The launcher verifies the effective cgroup memory ceiling at or below half physical memory and 480 GB using the production bounded() check. It requests a user scope if needed and stops if the limit cannot be verified. Snakemake uses 16 cores, two BAM slots of four threads each, eight MAAPER workers and a memory budget of min(200000 MB, 11/12 of the ceiling). BLAS and OpenMP are limited to one thread. The cgroup peak can include earlier processes in an existing scope. The child RSS field is the largest child process measurement.

## Provenance and dependencies

The root tasks delegate to the dedicated Linux Pixi lock. It pins R 4.3.3, GenomicFeatures 1.54.1, GenomicAlignments 1.38.0, Rsamtools 2.18.0, samtools 1.21, pysam 0.23.3 and Snakemake 8.30.0. GenomicFeatures 1.54.1 provides makeTxDbFromGFF directly. The installation test imports a small GTF and checks that txdbmaker is absent. The source is [MAAPER 1.1.1 at the pinned revision](https://github.com/Vivianstats/MAAPER/tree/907b16cb8c3c27c2fab506b187fb61a01ca81ff9). The method is described by [Li et al. (2021)](https://doi.org/10.1186/s13059-021-02429-5).

The download rule caches the original archive and authors’ mouse PolyA_DB RDS in work/maaper/references. SHA-256 values are pinned in config.yaml. The dedicated R library is work/maaper/library. BAMs, indexes and audit JSONs go to work/maaper/bam. Staged outputs are published by rename after validation. Inspect logs/maaper after a failure, including training.log for native messages.

The launcher resolves the repository root before importing the production helpers, including when Pixi starts it in the MAAPER directory. A systemd scope reuses the active Python interpreter and inherited Pixi environment. Before testing, checking, fitting or summarizing, R loads GenomeInfoDbData and GenomeInfoDb. If the data package is absent, the launcher verifies and installs the locked 1.2.11 source into the pilot library and retries the load. Pixi post-link scripts stay disabled.

The fit depends on the pinned package, reference, GTF, BAMs, indexes, native settings and seed 42. The summary depends on the fit, FASTA, BAMs, reporting settings and analysis code. Plot edits only affect Figure 2. Keep the complete input directory and Snakemake metadata available for incremental reruns.

## Numerical interpretation

- BAMs retain QC-passing primary mapped reads with integer NH = 1, including duplicate flags and low MAPQ. SAM mask 0xB04 excludes unmapped, secondary, vendor-fail and supplementary alignments. Read positions and forward orientation are preserved. BAM QC reports the original total, primary mapped before vendor QC, primary passing vendor QC, retained unique counts, percent retained of all records, NH among QC-passing primary reads and retained length/MAPQ/strand counts. Histograms use value:count pairs.
- Native result.rds is keyed by PolyA_DB gene name. MAAPER matches the first Ensemble.ID in each group to the unversioned GTF ID and uses the first matching group. The supplied RDS contains 24,352 groups and 236,455 sites, with 1,471 repeated first-ID entries, two groups with multiple IDs and 13 with mixed strands. The audit reports these and GTF ambiguity. Ambiguous and incompatible mappings are excluded from the tandem subset. Native results include NULL entries for unmatched groups. The first filtering stage counts matched native names.
- Native training uses single-site genes. Training counts come from the run log and modes from the full density grid. The diagnostic count of local peaks at least 10% of the maximum is descriptive and sensitive to grid fluctuations. The published ~190 nt peak is a reference for inspection. The supplied PAS data lack the LOCATION field checked in one native helper. The training worker checks Intron.exon.location and excludes intronic sites.
- The primary test uses pval.paired with positive assigned totals in all three matched pairs and a finite p-value in [0,1]. BH is applied once across this entire universe. With three pairs the native test can retain only the two most abundant sites for genes with more than two sites. The unrestricted genes table includes the pooled p-value, Fisher statistics, RED and RLD, and the site IDs used for RED. Native paired inference is gene-level. RED site IDs identify the RED calculation only. Three pairs limit precision.
- All positions are 1-based and intervals inclusive. PAS IDs use chromosome:position:strand. A tandem event requires exactly two terminal or single-exon sites within one transcript's terminal exon and annotated 3′ UTR. Generic GENCODE UTR records are classified relative to the transcript CDS. Both sites must share one UTR interval. Supporting transcript IDs are listed in lexical order. The first supplies the displayed exon and UTR. Alternative terminal exon candidates have separate terminal exon support and no common terminal exon. Multi-site, single-site, intronic and unresolved events remain in the unrestricted table.
- Proximal is first in transcriptional order. Distal change uses the full-precision alp_alt condition proportions. Replicate usage uses fraclist matrices in A/B/C order with columns D1/D3. These are hard assignments, so their average can differ from the mixture estimate. Single-site results have no native fraclist and carry missing hard fractions. The D3 minus D1 change is positive for lengthening and negative for shortening.
- Candidates require paired BH FDR < 0.01 and absolute change ≥ 0.10. The effect threshold is project-specific. Sequence QC examines bases −50 to −1 and +1 to +20 relative to the PAS in transcriptional orientation. It records the upstream motif at −40 to −10 and flags ≥12 downstream adenines or ≥6 consecutive adenines. Ambiguous or unavailable sequence yields missing QC. These exploratory heuristics leave the fit and candidate set intact.
- Loci require complete unflagged QC, ≥200 nt separation, ≥50 assigned reads per library and consistent hard-assignment change across all pairs. Ranking uses FDR, decreasing absolute change and stable gene ID. Coverage uses strand-specific aligned CIGAR blocks per million retained reads across the clipped interval from 600 nt upstream of proximal to 200 nt downstream of distal. Reads are near-site evidence. Alternative splicing and internal priming can complicate interpretation.

## Review package

Retrieve results/maaper/d3_vs_d1/figures/ in full, including Figure2_pilot.pdf, Figure2_pilot.svg, Figure2_pilot.png (450 dpi), Figure2_legend.md and panel_A.tsv through panel_F.tsv. Include the complete qc/, tables/ and provenance/ directories. Start with qc/summary.md, filtering_summary.tsv, fit_summary.tsv, failed_genes.tsv, reference_qc.tsv and training_summary.tsv. Inspect the unrestricted genes.tsv, pas.tsv and replicate_usage.tsv alongside tandem_utr.tsv, candidates.tsv and selected_loci.tsv. The native/ directory contains the unrounded RDS files, text exports, training log, session and BAM order for independent auditing. Keep the native files available on the server.

The local synthetic fixture exercises both strands, splice gaps, BH eligibility, ambiguous IDs, sequence QC, locus ranking and empty candidate sets. The installed-package smoke test uses one single-site and one multi-site gene. Biological interpretation requires the server results.

## Exploratory Figure 2

Run from the repository root against the completed biological pilot. These tasks read existing tables and QC directly. The figure task uses an existing portable coverage table when present. Otherwise it extracts the two loci from the six indexed pilot BAMs. To refresh coverage explicitly, run the extraction task first.

```sh
pixi run --locked maaper-exploratory-coverage
pixi run --locked maaper-exploratory
pixi run --locked -m analysis/apa/maaper/pixi.toml python -m unittest discover -s analysis/apa/maaper/tests -p 'test_*.py' -v
pixi run --locked -m analysis/apa/maaper/pixi.toml Rscript --vanilla analysis/apa/maaper/tests/exploratory.R
```

The R regression test uses the completed biological exports and disposable synthetic coverage. The Python test uses synthetic alignment blocks. The extractor checks indexed mapped totals against bam_qc.tsv before writing coverage.tsv. The renderer checks sample identities, denominators, strands and complete per-base windows. All exploratory outputs go under results/maaper/d3_vs_d1/exploratory/. The audit includes every eligible tandem gene and the original statistical annotations. The selected events are descriptive.

For Mac rendering, copy exploratory/coverage.tsv into the same relative path alongside the pilot tables/ and qc/ directories. Use local R with data.table, yaml, ggplot2, patchwork and ggrepel. The Mac renderer uses Quartz for PDF and falls back to Quartz for PNG when ragg is unavailable. SVG requires svglite or pdftocairo on PATH.

```sh
Rscript --vanilla analysis/apa/maaper/exploratory.R
```

To regenerate selection tables and panel A–D data alone, append `prepare` to that R command. The original pilot figure and tables are independent of these commands.

# Annotated 3′ UTR coverage QC

Unzip in the adipo-slamseq root. Run from that root on Linux with Pixi installed.

    source local.env
    bash utr-qc/run.sh
    bash utr-qc/run.sh --flank 500 Nabp1 Dvl3
    bash utr-qc/run.sh --priority

These are alternative runs. Default targets are Nabp1, Mrpl15 and Qsox1.
The priority list contains the 91 selected day 3 versus day 1 genes. genes.tsv
maps the original 4,319 tested gene IDs to symbols. Use versioned IDs when ambiguous.
The isolated Pixi manifest pins direct packages. Keep the generated lockfile.
No GUI is needed. One BAM is processed at a time. If unindexed, each genomic
BAM is scanned once per invocation. Run a list of genes together to save I/O.

Inputs are work/upstream/results/align/DMSO_d{0,1,3,5,7}_{A,B,C}.bam,
results/apa_features.tsv and results/terminal_usage.tsv. No modifications to inputs.
Outputs are written under results/qc/utr_pileups. Reruns replace same-named plots.
One PDF per gene and one PNG per retained region, ordered distal first.
Default margin is 250 bases on each side. Coordinates ascend on both strands.
The shaded interval is the retained region. R1 denotes the most distal retained end,
which appears on the left for minus-strand genes. Labels R1 etc. are display ranks.

Each track is raw depth of aligned bases on the feature strand from primary
single-end STAR alignments with NH=1, excluding unmapped, QC-failed, secondary
and supplementary records. Duplicate flags are retained. No TC filter or cycle
mask is applied to coverage. Depth scales are shared within each page only.
Introns, deletions and soft clips do not contribute. Coverage can include
ambiguous reads and same-strand neighboring genes. Look for reproducible peaks
and shifts across series. Compare the percentage panel to assess relative usage.
Percentages are imported from the original pipeline using resolved region counts.
Missing usage is NA. Peaks alone cannot establish cleavage sites or distinguish
alternative terminal exon choice from tandem polyadenylation.

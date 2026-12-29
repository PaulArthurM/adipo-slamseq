# Continuous 3′ UTR locus QC
Run from the adipo-slamseq root on the Linux server. Choose one command after sourcing local.env.

    bash locus-qc/run.sh
    bash locus-qc/run.sh Nabp1 Dvl3
    bash locus-qc/run.sh --priority
    bash locus-qc/run.sh --pas /path/to/mm10.bed.gz Nabp1 Mrpl15 Qsox1

Defaults to Nabp1, Mrpl15, Qsox1. --priority selects the 91 paired candidates.
A new environment is created inside locus-qc by Pixi. Keep the generated lockfile.
Uses the existing 15 genomic STAR BAMs, their -Log.final.out files, the M25 GTF,
GRCm38 genome, results/terminal_usage.tsv and results/apa_features.tsv.
Scans unindexed BAMs once each per invocation. Uses temporary disk in the output
directory. Writes one PDF and PNG per gene under results/qc/locus_qc. Repeating
the command replaces those figures. No alignment, fitting or source edits.

The genomic interval spans all observed regions of the gene plus 500 bases on
each side. All exons are clipped at plot edges. Coordinates increase to the right.
R1 is the distal retained region. Single-end forward-stranded STAR unique primary
alignments excluding QC failures are counted over aligned blocks. Depth is divided
by millions of uniquely mapped reads from STAR, averaged within genomic bins,
then averaged equally over series for the black trace. All five days share a scale.
d0 labels correspond to historical day −2. Overlapping genes may contribute.
The coverage tracks are independent of ambiguous feature filtering and dropout
adjustment. Compare them with the existing usage estimates.

--pas accepts an optional mouse GRCm38 BED6 or BED6+ file (plain or gzipped,
0-based half-open, strand column 6). Check assembly and atlas version first.
Triangles mark interval midpoints. Without the file, no atlas comparison is made.
A-rich ticks flag starts of oriented 10-base windows containing at least 8 As,
an exploratory internal priming screen that does not test the cleavage coordinate.

overlap.tsv is a geometry screen of the 91 candidates. Values are maximum pairwise
intersection lengths within the same gene in bases. The last column compares only
the distal retained interval against excluded observed regions. Zero cannot rule
out other ambiguity. Recreate with python locus-qc/audit.py from the project root
(writes overlap.tsv in current folder). No read or atlas evidence enters this screen.

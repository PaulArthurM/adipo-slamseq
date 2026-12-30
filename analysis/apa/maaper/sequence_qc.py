"""1-based PAS positions. Sequence windows exclude the PAS nucleotide."""
import csv
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def contexts(fasta, chrom, pos, strand):
    size = fasta.get_reference_length(chrom)
    lo, hi = (pos-51, pos+20) if strand == "+" else (pos-21, pos+50)
    if lo < 0 or hi > size:
        return None
    seq = fasta.fetch(chrom, lo, hi).upper()
    if len(seq) != 71 or re.search("[^ACGT]", seq):
        return None
    if strand == "-":
        seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return seq[:50], seq[51:]


def audit(fasta, row):
    key = [row[x] for x in ("gene_id", "pas_id", "chrom", "strand", "position")]
    pair = contexts(fasta, key[2], int(key[4]), key[3])
    if pair is None:
        return key + ["NA"]*5
    upstream, downstream = pair
    count = downstream.count("A")
    tract = max(map(len, re.findall("A+", downstream)), default=0)
    motif = bool(re.search("AATAAA|ATTAAA", upstream[10:41]))
    return key + [count, count/20, tract, motif, count >= 12 or tract >= 6]


def coverage(bam, chrom, lo, hi, strand, total, starts=None):
    """Difference array over aligned blocks, excluding skipped and deleted bases."""
    changes = [0]*(hi-lo+2)
    for read in bam.fetch(chrom, lo-1, hi):
        if read.is_reverse != (strand == "-"):
            continue
        blocks = read.get_blocks()
        if starts is not None and blocks:
            # First aligned base in transcriptional order, 1-based.
            anchor = blocks[-1][1] if read.is_reverse else blocks[0][0] + 1
            if lo <= anchor <= hi:
                starts[anchor] += 1
        for start, end in blocks:
            left, right = max(start, lo-1), min(end, hi)
            if left < right:
                changes[left-lo+1] += 1
                changes[right-lo+1] -= 1
    count = 0
    for i, delta in enumerate(changes[:-1]):
        count += delta
        yield lo+i, count * 1e6 / total


def rows(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def writer(handle, columns):
    obj = csv.writer(handle, delimiter="\t", lineterminator="\n")
    obj.writerow(columns.split())
    return obj


def sequence(path, qc, tables, bams):
    import pysam

    with tempfile.TemporaryDirectory() as tmp:
        link = Path(tmp)/"reference.fa"
        link.symlink_to(path.resolve())
        subprocess.run(["samtools", "faidx", link], check=True)
        with pysam.FastaFile(str(link)) as fa:
            sizes = dict(zip(fa.references, fa.lengths))
            for bam in bams:
                stats = json.loads(bam.with_suffix(".json").read_text())
                if any(sizes.get(chrom) != length for chrom, length in stats["sizes"].items()):
                    raise ValueError(f"FASTA and BAM header mismatch: {bam}")
            with (qc/"chromosomes.tsv").open("w") as handle:
                writer(handle, "chrom size").writerows(sizes.items())
            with (qc/"internal_priming.tsv").open("w") as handle:
                out = writer(handle, "gene_id pas_id chrom strand position A_count A_fraction longest_A motif flagged")
                for row in rows(tables/"pas.tsv"):
                    out.writerow(audit(fa, row))


def tracks(qc, tables, bams):
    import pysam

    loci = list(rows(tables/"selected_loci.tsv"))
    sizes = {x["chrom"]: int(x["size"]) for x in rows(qc/"chromosomes.tsv")}
    with (tables/"coverage.tsv").open("w") as handle:
        out = writer(handle, "gene_id sample position cpm")
        for path in bams:
            total = json.loads(path.with_suffix(".json").read_text())["unique_primary"]
            with pysam.AlignmentFile(path) as bam:
                for row in loci:
                    chrom, strand = row["chrom"], row["strand"]
                    p, d = int(row["proximal"]), int(row["distal"])
                    lo, hi = (p-600, d+200) if strand == "+" else (d-200, p+600)
                    for pos, cpm in coverage(bam, chrom, max(1,lo), min(hi,sizes[chrom]), strand, total):
                        out.writerow([row["gene_id"], path.stem, pos, cpm])


if __name__ == "__main__":
    action, fasta, qc, tables, *bams = sys.argv[1:]
    if action == "sequence":
        sequence(Path(fasta), Path(qc), Path(tables), list(map(Path, bams)))
    else:
        tracks(Path(qc), Path(tables), list(map(Path, bams)))

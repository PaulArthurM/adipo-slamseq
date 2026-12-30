"""Extract portable, strand-specific CPM from existing pilot BAMs only."""
from collections import Counter
from pathlib import Path
import tempfile

from sequence_qc import coverage, rows, writer


def extract(root, bams, diagnostics=False):
    import pysam

    directory = root / "exploratory"
    table = "exploratory_events.tsv" if diagnostics else "exploratory_selected_loci.tsv"
    loci = list(rows(directory / table))
    qc = {row["sample"]: row for row in rows(root / "qc/bam_qc.tsv")}
    if not loci or (not diagnostics and len(loci) != 2) or len(bams) != 6 or {p.stem for p in bams} != set(qc):
        raise ValueError("Expected verified loci and six matched pilot BAMs")
    if diagnostics and any(row["selected"] != "TRUE" for row in loci):
        raise ValueError("Diagnostics require selected exploratory events")
    with tempfile.TemporaryDirectory(dir=directory) as temp:
        path = Path(temp) / "coverage.tsv"
        with path.open("w") as handle:
            columns = "gene_id sample chrom strand position retained_mapped cpm"
            output = writer(handle, columns + (" read_starts" if diagnostics else ""))
            for bam_path in bams:
                if not bam_path.is_file():
                    raise FileNotFoundError(f"Missing existing pilot BAM: {bam_path}")
                sample = bam_path.stem
                total = int(qc[sample]["unique_primary"])
                with pysam.AlignmentFile(bam_path, require_index=True) as bam:
                    if (bam.header.to_dict()["HD"]["SO"] != "coordinate" or
                            bam.mapped != total or bam.unmapped != 0 or total <= 0):
                        raise ValueError(f"Invalid sort order or retained count for {sample}")
                    for locus in loci:
                        chrom, strand = locus["chrom"], locus["strand"]
                        p, d = int(locus["proximal"]), int(locus["distal"])
                        lo, hi = (p-600, d+200) if strand == "+" else (d-200, p+600)
                        if lo < 1 or hi > bam.get_reference_length(chrom):
                            raise ValueError(f"Window outside {chrom} for {sample}")
                        starts = Counter() if diagnostics else None
                        for position, cpm in coverage(bam, chrom, lo, hi, strand, total, starts):
                            record = [locus["gene_id"], sample, chrom, strand, position, total, cpm]
                            if diagnostics:
                                record.append(starts[position])
                            output.writerow(record)
        path.replace(directory / ("diagnostic_coverage.tsv" if diagnostics else "coverage.tsv"))

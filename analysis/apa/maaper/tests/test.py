"""Disposable BAMs, strand tests, synthetic summaries and native smoke test."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import pysam

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
from prepare_bams import prepare, audit
from sequence_qc import contexts, audit as priming, coverage
from run import validate_design, SAMPLES, CFG


def make_bam(path, sample, missing=False):
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 40000}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        def emit(start, flag=0, nh=1, cigar="50M"):
            row = pysam.AlignedSegment()
            row.query_name = f"read{start}_{flag}"
            row.flag = flag
            row.reference_id = 0
            row.reference_start = start
            row.mapping_quality = 0
            row.cigarstring = cigar
            row.query_sequence = "C"*50
            if nh is not None:
                row.set_tag("NH", nh, value_type="i")
            bam.write(row)

        for flag in [4, 256, 512, 2048, 1024]:
            emit(20, flag)
        emit(25, nh=2)
        emit(40, nh=None if missing else 1, cigar="25M100N25M")
        for i in range(1, 13):
            reverse = i % 2 == 0
            for j in range(200):
                distal = j < (40 if (sample < 3) != reverse else 160)
                pos = 2500*i + (1400 if distal != reverse else 850)
                offset = 45 + j % 80
                emit(pos+offset-50 if reverse else pos-offset-1, 16 if reverse else 0)


def check_sequence(path):
    pysam.faidx(str(path))
    with pysam.FastaFile(str(path)) as fa:
        for strand, pos in [("+", 3350), ("-", 5850)]:
            upstream, downstream = contexts(fa, "chr1", pos, strand)
            assert upstream[10:16] == "AATAAA"
            assert downstream.count("A") == 6
            row = dict(gene_id="g", pas_id="p", chrom="chr1", position=pos, strand=strand)
            assert priming(fa, row)[-2:] == [True, True]
        assert contexts(fa, "chr1", 1, "-") is None
        assert contexts(fa, "chr1", 100, "+") is None


def main():
    validate_design()
    os.environ["MAAPER_PYTHON"] = sys.executable
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        Path("analysis/apa").mkdir(parents=True)
        Path("analysis/apa/maaper").symlink_to(HERE)
        fasta = Path(CFG["fasta"])
        fasta.parent.mkdir(parents=True)
        seq = list("C"*40000)
        seq[99] = "N"
        for pos in [3350, 5850]:
            if pos == 3350:
                seq[pos-41:pos-35] = "AATAAA"
                seq[pos:pos+6] = "AAAAAA"
            else:
                seq[pos+34:pos+40] = "TTTATT"
                seq[pos-7:pos-1] = "TTTTTT"
        fasta.write_text(">chr1\n"+"".join(seq)+"\n")
        check_sequence(fasta)
        make_bam("missing.bam", 0, True)
        try:
            audit("missing.bam")
        except ValueError as exc:
            assert "NH" in str(exc)
        else:
            raise AssertionError("Missing NH accepted")
        for i, name in enumerate(SAMPLES):
            original = Path(name+".bam")
            make_bam(original, i)
            dest = Path("work/maaper/bam")/original.name
            prepare(original, dest, 4)
            with pysam.AlignmentFile(dest) as bam:
                assert bam.count() == 2402
                assert any(read.is_duplicate for read in bam.fetch("chr1", 0, 40))
                data = dict(coverage(bam, "chr1", 41, 190, "+", 2402))
                assert data[65] > 0 and data[71] == data[165] == 0 and data[166] > 0
        subprocess.run(["Rscript", "--vanilla", HERE/"tests/test.R"], check=True)
        print("BAM filtering, strand, splice blocks and sequence QC passed")


if __name__ == "__main__":
    main()

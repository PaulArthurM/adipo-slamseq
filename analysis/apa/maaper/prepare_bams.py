"""Audit the complete input, then filter and sort with locked samtools."""
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import pysam

EXCLUDE = 0x4 | 0x100 | 0x200 | 0x800


def check_nh(path):
    with pysam.AlignmentFile(path) as bam:
        for read in bam.fetch(until_eof=True):
            if not read.flag & EXCLUDE:
                if not read.has_tag("NH"):
                    raise ValueError(f"{path}: missing NH on {read.query_name}")
                return dict(zip(bam.references,bam.lengths))
    raise ValueError(f"{path}: no primary mapped reads passing QC")


def audit(path):
    nh, length, mapq = Counter(), Counter(), Counter()
    total = primary = retained = reverse = 0
    with pysam.AlignmentFile(path) as bam:
        sizes = dict(zip(bam.references, bam.lengths))
        for read in bam.fetch(until_eof=True):
            total += 1
            if read.flag & (0x4 | 0x100 | 0x800):
                continue
            primary += 1
            if read.flag & EXCLUDE:
                continue
            value, kind = read.get_tag("NH", with_value_type=True) if read.has_tag("NH") else (None, None)
            if kind not in ("c", "C", "s", "S", "i", "I") or value < 1:
                raise ValueError(f"{path}: missing or invalid NH on {read.query_name}")
            nh[value] += 1
            if value != 1:
                continue
            if (read.is_paired or read.reference_start < 0 or not read.reference_end
                    or read.reference_end > sizes[read.reference_name] or not read.query_length):
                raise ValueError(f"{path}: invalid single-end alignment {read.query_name}")
            retained += 1
            reverse += int(read.is_reverse)
            length[read.query_length] += 1
            mapq[read.mapping_quality] += 1
    if not retained:
        raise ValueError(f"{path}: no eligible NH:i:1 alignments")
    return dict(original=total, primary_mapped=primary, qc_pass_primary=sum(nh.values()),
                unique_primary=retained, retained_pct=100*retained/total,
                forward=retained-reverse, reverse=reverse, length=length, mapq=mapq,
                nh=nh, sizes=sizes)


def prepare(path, output, threads):
    check_nh(path)
    stats = audit(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp, tempfile.TemporaryDirectory(
            dir=os.getenv("TMPDIR")) as scratch:
        bam = Path(tmp) / output.name
        with subprocess.Popen(["samtools", "view", "-u", "-F", str(EXCLUDE), "-d", "NH:1", path],
                              stdout=subprocess.PIPE) as view:
            subprocess.run(["samtools", "sort", "-@", str(threads-2), "-m", "1G", "-T",
                            str(Path(scratch)/"sort"), "-o", bam, "-"], stdin=view.stdout, check=True)
            if view.wait():
                raise RuntimeError("samtools view failed")
        subprocess.run(["samtools", "quickcheck", bam], check=True)
        subprocess.run(["samtools", "index", bam], check=True)
        with pysam.AlignmentFile(bam) as handle:
            if handle.header.to_dict()["HD"]["SO"] != "coordinate" or not handle.check_index():
                raise ValueError("Invalid coordinate sort or index")
            first = next(handle.fetch(until_eof=True))
            region = f"{first.reference_name}:{first.reference_start+1}-{first.reference_start+1}"
        count = int(subprocess.check_output(["samtools", "view", "-c", bam, region]))
        total = int(subprocess.check_output(["samtools", "view", "-c", bam]))
        if not count or total != stats["unique_primary"]:
            raise ValueError("Index query or retained count failed")
        stats.update(sorted=True, indexed=True, quickcheck=True, query_count=count)
        info = bam.with_suffix(".json")
        info.write_text(json.dumps(stats))
        bam.replace(output)
        Path(str(bam)+".bai").replace(str(output)+".bai")
        info.replace(output.with_suffix(".json"))


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))

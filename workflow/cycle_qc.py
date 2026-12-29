"""Read-only QC for adipo-slamseq QuantSeq FWD SE50 genomic STAR alignments."""
import argparse
import csv
import os
import random
import sys
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

UP = Path("work/upstream")
BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")
MUTS = ["TC", "TA", "TG"] + [a+b for a in "ACG" for b in BASES if a != b]
MASKS = [(0,0), (3,0), (5,0), (8,0), (10,0), (0,3), (0,5), (5,3), (5,5)]
BANDS = [(1,3), (4,5), (6,10), (11,20), (21,40), (41,45), (46,50)]


def ensure_pysam():
    try:
        import pysam
        return pysam
    except ImportError:
        for exe in sorted((UP / ".snakemake/conda").glob("*/bin/python")):
            if subprocess.run([exe, "-c", "import pysam"], stderr=subprocess.DEVNULL).returncode == 0:
                os.execv(exe, [str(exe), *sys.argv])
        sys.exit("No usable pysam. Try pixi exec --spec pysam=0.23.3 python cycle_qc.py")


def load_mask(path):
    sites = defaultdict(set)
    with path.open() as handle:
        for line in handle:
            if line.strip():
                parts = line.strip().split(":")
                if len(parts) < 4:
                    raise ValueError(f"Unexpected SNP mask format in {path}")
                sites[":".join(parts[2:-1])].add(int(parts[-1])-1)
    print("Masked positions:", sum(map(len, sites.values())), flush=True)
    return sites


def collect(bam, sites, fraction, seed):
    # Uniformly subsample the entire unsorted BAM, not only its first records.
    rng = random.Random(seed)
    bins = defaultdict(Counter)
    reads = Counter()
    for r in bam.fetch(until_eof=True):
        if rng.random() >= fraction or r.flag & 0xf0c or r.mapping_quality < 2:
            continue
        if r.is_paired:
            raise ValueError("Expected single-end reads")
        if not r.has_tag("MD") or not r.has_tag("NH"):
            raise ValueError("STAR MD and NH tags required")
        # Restrict to unambiguous alignments; omit indels and clipped reads.
        if r.get_tag("NH") != 1 or any(op not in (0,3,7,8) for op,_ in r.cigartuples):
            continue
        seq, quals = r.query_sequence, r.query_qualities
        if quals is None or not seq:
            continue
        length = len(seq)
        if length > 50:
            raise ValueError("Unexpected read length above 50 nt")
        rev = r.is_reverse
        strand = "-" if rev else "+"
        reads[strand] += 1
        mask = sites.get(r.reference_name, ())
        for q,p,ref in r.get_aligned_pairs(matches_only=True, with_seq=True):
            if quals[q] < 30 or p in mask or not ref:
                continue
            pair = ref.upper()+seq[q]
            if pair[0] not in BASES or pair[1] not in BASES:
                continue
            # Return reverse alignments to the original FWD read orientation.
            if rev:
                pair = pair.translate(COMP)
            cycle = length-q if rev else q+1
            bins[strand,length,cycle][pair] += 1
    if not sum(reads.values()):
        raise ValueError("No eligible reads")
    return bins, reads


def combine(bins, left=0, right=0, strand=None, first=1, last=50):
    total = Counter()
    for (s,length,i), counts in bins.items():
        if (strand is None or strand == s) and left < i <= length-right and first <= i <= last:
            total.update(counts)
    return total


def metrics(counts):
    den = {b:sum(counts[b+x] for x in BASES) for b in BASES}
    row = {"n"+b:v for b,v in den.items()}
    for m in MUTS:
        row[m+"_pct"] = 100*counts[m]/den[m[0]] if den[m[0]] else None
    return row


def table(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t",lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:round(v,6) if isinstance(v,float) else v for k,v in row.items()})


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--fraction",type=float,default=0.005,help="Fraction sampled per alignment")
    opt = args.parse_args()
    if not 0 < opt.fraction <= 1:
        args.error("Use a fraction in (0,1]")
    pysam = ensure_pysam()
    out = Path("results/qc/cycles")
    out.mkdir(parents=True,exist_ok=True)
    with open("config/samples.tsv") as handle:
        samples = [x["sample"] for x in csv.DictReader(handle, delimiter="\t")]
    if set(samples) != {f"DMSO_d{d}_{r}" for d in (0,1,3,5,7) for r in "ABC"} or len(samples)!=15:
        sys.exit("Check the 15 DMSO samples in config/samples.tsv")
    sites = load_mask(UP/"results/snps/snp.txt")
    positions, trims, stage = [], [], defaultdict(list)
    for index,sample in enumerate(samples):
        path = UP/"results/align"/(sample+".bam")
        with pysam.AlignmentFile(str(path),"rb") as bam:
            bins,reads = collect(bam,sites,opt.fraction,1729+index)
        print(sample,dict(reads),flush=True)
        day = sample.split("_")[1]
        for strand in ("+","-",None):
            for i in range(1,51):
                positions.append(dict(sample=sample,strand=strand or "both",cycle=i,
                    **metrics(combine(bins,strand=strand,first=i,last=i))))
        base = metrics(combine(bins))["nT"]
        if not base:
            sys.exit("No T coverage in "+sample)
        for left,right in MASKS:
            row = metrics(combine(bins,left,right))
            row["T_retained_pct"] = 100*row["nT"]/base
            trims.append(dict(sample=sample,skip5=left,skip3=right,reads=sum(reads.values()),**row))
            stage[day,"mask",left,right].append(row)
        for first,last in BANDS:
            row = metrics(combine(bins,first=first,last=last))
            stage[day,"cycles",first,last].append(row)
    table(out/"by_cycle.tsv",positions)
    table(out/"by_sample.tsv",trims)
    summary = []
    for (day,kind,a,b), group in sorted(stage.items()):
        fields = [m+"_pct" for m in MUTS]+["T_retained_pct"]
        values = {k:mean(r[k] for r in group) if all(r.get(k) is not None for r in group)
                  else None for k in fields}
        summary.append(dict(day=day,comparison=kind,a=a,b=b,**values))
    table(out/"summary.tsv",summary)
    print("Wrote",out)


if __name__=="__main__":
    main()

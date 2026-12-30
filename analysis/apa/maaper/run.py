"""Root entry point for the isolated MAAPER workflow."""
import argparse
import csv
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile
import time

import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
# workflow.run reads config/pipeline.yaml at import time.
os.chdir(ROOT)
sys.path.insert(0, str(ROOT))
from workflow.run import CAP, bounded, digest, fetch, CONFIG

WORK = Path("work/maaper")
OUT = Path("results/maaper/d3_vs_d1")
ARCHIVE = WORK / "references/MAAPER.tar.gz"
PAS = WORK / "references/mouse.PAS.mm10.rds"
LIB = WORK / "library"
CFG = yaml.safe_load((HERE / "config.yaml").read_text())
SAMPLES = CFG["samples"]
INPUTS = [Path(f"work/upstream/results/align/{s}.bam") for s in SAMPLES]
BAMS = [WORK / f"bam/{s}.bam" for s in SAMPLES]


def validate_design():
    with open("config/samples.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected = [(f"DMSO_d{day}_{rep}", str(day), rep) for day in (1, 3) for rep in "ABC"]
    selected = [(r["sample"], r["day"], r["replicate"]) for r in rows if r["sample"] in SAMPLES]
    if sorted(selected) != sorted(expected) or SAMPLES != [x[0] for x in expected]:
        raise ValueError("Expected D1 ABC then D3 ABC, matched by replicate")
    upstream = CONFIG["upstream"]
    if upstream["PE"] or upstream["strandedness"] != "forward" or upstream["aligner"] != "star":
        raise ValueError("Expected forward single-end STAR alignments")


def references():
    fetch("https://codeload.github.com/Vivianstats/MAAPER/tar.gz/" + CFG["revision"],
          ARCHIVE, CFG["archive_sha256"])
    fetch("https://raw.githubusercontent.com/Vivianstats/data-pkg/main/MAAPER/PolyA_DB/"
          "mouse.PAS.mm10.rds", PAS, CFG["pas_sha256"])


def ensure_genome_data():
    # The locked Bioconda package delegates installation to a post-link hook.
    # Probe R itself, since a working installation may already be available.
    probe = ["Rscript", "--vanilla", "-e", """
        if (!length(find.package("GenomeInfoDbData", quiet=TRUE))) quit(status=2)
        loadNamespace("GenomeInfoDbData")
        loadNamespace("GenomeInfoDb")
        message("GenomeInfoDbData ", packageVersion("GenomeInfoDbData"), " at ",
                find.package("GenomeInfoDbData"))
    """]
    status = subprocess.run(probe).returncode
    if status == 2:
        archive = WORK / "references/GenomeInfoDbData_1.2.11.tar.gz"
        fetch("https://bioconductor.org/packages/3.18/data/annotation/src/contrib/" + archive.name,
              archive, "311fe287842e6161f24fc1faaa824a6d5ce88afcbf4c0203f5e309456e667bc2")
        with tempfile.TemporaryDirectory(dir=WORK) as tmp:
            subprocess.run(["R", "CMD", "INSTALL", "--library=" + tmp, archive], check=True)
            Path(tmp, "GenomeInfoDbData").rename(LIB / "GenomeInfoDbData")
        subprocess.run(probe, check=True)
    elif status:
        raise subprocess.CalledProcessError(status, probe)


def install():
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        subprocess.run(["R", "CMD", "INSTALL", "--library=" + tmp, ARCHIVE], check=True)
        subprocess.run(["Rscript", "--vanilla", HERE / "check.R", tmp], check=True)
        Path(tmp, "MAAPER").rename(LIB / "MAAPER")


def check_references():
    # The production manifest hashes the compressed download, not the expanded file.
    for key in ("gtf", "fasta"):
        path = Path(CFG[key])
        if not path.is_file():
            raise FileNotFoundError(path)
        archive = Path(str(path)+".gz")
        if archive.exists() and digest(archive, "md5") != CONFIG["references"][path.name]:
            raise ValueError(f"Reference checksum mismatch: {archive}")


def check_inputs():
    check_references()
    subprocess.run(["samtools", "quickcheck", *INPUTS], check=True)
    from prepare_bams import check_nh
    headers = [check_nh(path) for path in INPUTS]
    if any(header != headers[0] for header in headers[1:]):
        raise ValueError("BAM sequence names or lengths differ across libraries")


def capture(*cmd):
    return subprocess.check_output(cmd, text=True).strip()


def provenance(action, start, budget):
    folder = OUT / "provenance"
    folder.mkdir(parents=True, exist_ok=True)
    record = dict(action=action, git=capture("git", "rev-parse", "HEAD"),
                  status=capture("git", "status", "--short"),
                  lock_sha256=digest(HERE / "pixi.lock"),
                  samtools=capture("samtools", "--version"),
                  config=CFG, inputs=list(map(str, INPUTS)), filtered=list(map(str, BAMS)),
                  expected_compressed_md5=CONFIG["references"], budget_mb=budget,
                  elapsed_seconds=time.monotonic() - start,
                  max_child_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::"):
            peak = Path("/sys/fs/cgroup") / line[3:].lstrip("/") / "memory.peak"
            if peak.exists():
                record["cgroup_peak_bytes"] = int(peak.read_text())
    record["root_lock_sha256"] = digest(Path("pixi.lock"))
    record["matching"] = "Assumed by differentiation series A, B, C"
    record["method"] = "Li et al. 2021, doi:10.1186/s13059-021-02429-5"
    record["native_options"] = dict(run="all", subset=None, region="all", gtf_rds=None,
                                    verbose=False, paired=True, bed=False)
    record["bam_filter"] = "Exclude 0xB04, require NH:i:1, keep duplicates"
    path = folder / f"{action}.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, indent=2))
    tmp.replace(path)


def enter_scope(cap):
    # A scope inherits the caller's Pixi environment. Reuse its interpreter.
    os.environ["MAAPER_SCOPED"] = "1"
    subprocess.run(["systemd-run", "--user", "--scope", "-p", f"MemoryMax={cap}",
                    sys.executable, HERE / "run.py", *sys.argv[1:]], cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["test", "check", "pilot", "qc", "figure",
                                           "exploratory", "exploratory-coverage", "exploratory-diagnostics"])
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    validate_design()
    start = time.monotonic()
    physical = next(int(line.split()[1]) * 1024 for line in Path("/proc/meminfo").read_text().splitlines()
                    if line.startswith("MemTotal:"))
    cap = min(CAP, physical // 2)
    if not bounded(cap):
        if os.getenv("MAAPER_SCOPED") or not shutil.which("systemd-run"):
            sys.exit(f"Verified cgroup v2 memory.max <= {cap} bytes required")
        enter_scope(cap)
        return
    budget = min(200000, cap * 11 // 12 // 1000000)
    os.environ["MAAPER_BUDGET_MB"] = str(budget)
    for name in ("OPENBLAS", "MKL", "OMP", "BLIS", "NUMEXPR", "VECLIB_MAXIMUM"):
        os.environ[name + "_NUM_THREADS"] = "1"
    os.environ.update(R_LIBS_USER=str(LIB.resolve()), R_LIBS="", R_LIBS_SITE="", R_ENVIRON_USER="/dev/null",
                      R_PROFILE_USER="/dev/null", R_DATATABLE_NUM_THREADS="1")
    tmp = Path(os.getenv("TMPDIR", WORK / "tmp")).resolve()
    tmp.mkdir(parents=True, exist_ok=True)
    os.environ["TMPDIR"] = str(tmp)
    os.environ["MAAPER_PYTHON"] = sys.executable
    if args.action.startswith("exploratory"):
        if args.dry_run:
            sys.exit("Exploratory tasks read existing exports directly and have no DAG")
        script = HERE / "exploratory.R"
        if args.action == "exploratory-diagnostics":
            from exploratory_coverage import extract
            extract(OUT, BAMS, diagnostics=True)
            subprocess.run(["Rscript", "--vanilla", HERE / "diagnostics.R"], check=True)
            return
        coverage = OUT / "exploratory/coverage.tsv"
        if args.action == "exploratory-coverage" or not coverage.exists():
            from exploratory_coverage import extract
            subprocess.run(["Rscript", "--vanilla", script, "prepare"], check=True)
            extract(OUT, BAMS)
        if args.action == "exploratory":
            subprocess.run(["Rscript", "--vanilla", script], check=True)
        return
    LIB.mkdir(parents=True, exist_ok=True)
    if not args.dry_run and args.action != "figure":
        ensure_genome_data()
    if args.action == "test":
        subprocess.run([sys.executable, HERE / "tests/test_launcher.py"], check=True)
        references()
        with tempfile.TemporaryDirectory() as directory:
            os.environ["R_LIBS_USER"] = os.pathsep.join([directory, str(LIB.resolve())])
            subprocess.run(["R", "CMD", "INSTALL", "--library=" + directory, ARCHIVE], check=True)
            subprocess.run(["Rscript", "--vanilla", HERE / "check.R", directory], check=True)
            subprocess.run([sys.executable, HERE / "tests/test.py"], check=True)
        return
    if args.action in ("check", "pilot") and not args.dry_run:
        check_inputs()
    if args.action in ("pilot", "check") and not args.dry_run:
        for path, expected in [(ARCHIVE, CFG["archive_sha256"]), (PAS, CFG["pas_sha256"])]:
            if path.exists() and digest(path) != expected:
                raise ValueError(f"Invalid cached reference: {path}")
    if args.action == "qc" and not (OUT / "native/result.rds").exists():
        sys.exit("Existing MAAPER outputs required")
    target = args.action
    cmd = ["snakemake", "--snakefile", HERE / "Snakefile", "--cores", "16",
           "--resources", f"mem_mb={budget}", "bam_slots=2", "--rerun-incomplete",
           "--latency-wait", "120", "--rerun-triggers", "mtime", "params", "input", "code",
           "--", target]
    if args.dry_run:
        cmd.insert(1, "--dry-run")
    if args.action == "figure":
        cmd[1:1] = ["--allowed-rules", "figure"]
    subprocess.run(cmd, check=True)
    if not args.dry_run:
        provenance(args.action, start, budget)


if __name__ == "__main__":
    main()

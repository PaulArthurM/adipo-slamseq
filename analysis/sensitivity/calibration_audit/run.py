"""Read-only study inputs, verified source and one isolated R process."""
import hashlib
import csv
import io
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import tempfile

import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUTPUT = Path("results/qc/calibration_audit")
REVISION = "9323b0a7fd82c02e030a464ae4b8997b97ac2531"
SHA256 = "60c3f713d28fe8ce7f241c57f0c518abde12fe7482035fb5490acbc81b8a0a75"


def verified_source(content, full=False):
    if hashlib.sha256(content).hexdigest() != SHA256:
        raise ValueError("Unexpected EZbakR archive checksum")
    with tarfile.open(fileobj=io.BytesIO(content)) as tar:
        if full:
            # Synthetic downstream tests can execute the verified R source in
            # memory even on a host without the installed pinned package.
            return "\n".join(tar.extractfile(m).read().decode() for m in tar
                             if "/R/" in m.name and m.name.endswith(".R"))
        source = tar.extractfile(f"EZbakR-{REVISION}/R/Fractions.R").read().decode()
        helpers = tar.extractfile(f"EZbakR-{REVISION}/R/Helpers.R").read().decode()
    functions = []
    for name in ("log_add2", "tcmml", "fit_tcmm"):
        matches = re.findall(rf"^{name} <- function.*?^}}", source, re.M | re.S)
        if len(matches) != 1:
            raise ValueError(f"Unexpected definition of {name}")
        functions.extend(matches)
    functions.append(next(line for line in helpers.splitlines()
                          if line.startswith("inv_logit <- function")))
    return "\n".join(functions)


def enforce_limit():
    if not sys.platform.startswith("linux"):
        sys.exit("Production audit requires Linux with cgroup v2")
    memory = next(int(line.split()[1]) * 1024 for line in Path("/proc/meminfo").read_text().splitlines()
                  if line.startswith("MemTotal:"))
    cap = min(480_000_000_000, memory // 2)
    root = Path("/sys/fs/cgroup")
    group = next(line[3:] for line in Path("/proc/self/cgroup").read_text().splitlines()
                 if line.startswith("0::"))
    current = root / group.lstrip("/")
    while current.is_relative_to(root):
        limit = current / "memory.max"
        if limit.exists():
            value = limit.read_text().strip()
            if value.isdigit() and int(value) <= cap:
                return
        current = current.parent
    if os.environ.get("CALIBRATION_SCOPED"):
        sys.exit("Cannot verify the audit memory ceiling")
    os.environ["CALIBRATION_SCOPED"] = "1"
    os.execvp("systemd-run", ["systemd-run", "--user", "--scope", "-p", f"MemoryMax={cap}",
                              sys.executable, str(Path(sys.argv[0]).resolve()), *sys.argv[1:]])


def preserve_diagnostics(scratch, destination):
    # Keep completed audit tables, never a partially decompressed cB or
    # temporary R files. A failed run must not replace successful outputs.
    tables = [p for p in Path(scratch).iterdir()
              if p.is_file() and p.name.endswith((".tsv", ".tsv.gz"))]
    if tables:
        failed = Path(tempfile.mkdtemp(prefix="failed-", dir=destination))
        for table in tables:
            table.replace(failed / table.name)
        print(f"F100 validation failed. Diagnostic tables saved in {failed}", file=sys.stderr)


def main():
    os.chdir(ROOT)
    args = sys.argv[1:]
    fixture = "--test" in args
    modes = [arg[2:] for arg in args if arg in ("--factorial", "--downstream", "--f100")]
    if len(modes) > 1 or len(args) != len(modes) + int(fixture):
        sys.exit("Usage: run.py [--test] [--factorial | --downstream | --f100]")
    mode = modes[0] if modes else "audit"
    config = yaml.safe_load(Path("config/pipeline.yaml").read_text())
    if config["EZbakR"] != REVISION or config["upstream"]["min_end_distance"] != 10:
        sys.exit("Unexpected EZbakR revision or masking configuration")
    archive = Path("work/EZbakR.tar.gz")
    if not fixture:
        enforce_limit()
        with Path("config/samples.tsv").open() as manifest:
            samples = list(csv.DictReader(manifest, delimiter="\t"))
        expected = {f"DMSO_d{day}_{rep}" for day in (0, 1, 3, 5, 7) for rep in "ABC"}
        if len(samples) != 15 or {row["sample"] for row in samples} != expected:
            sys.exit("Expected the 15 DMSO libraries")
        for path in ("results/multistart_qc.tsv", "results/mutation_rates.tsv",
                     "work/upstream/results/cB/cB.csv.gz"):
            if not Path(path).is_file():
                sys.exit(f"Missing audit input: {path}")
        if mode != "audit":
            revision = (OUTPUT / "revision.txt").read_text().splitlines()
            workflow_hash = hashlib.sha256(Path("workflow/multistart.R").read_bytes()).hexdigest()
            if revision != [f"EZbakR {REVISION}", f"Archive SHA-256 {SHA256}",
                            f"Workflow SHA-256 {workflow_hash}"]:
                sys.exit("Previous audit provenance differs from the current calibration")
            if not (OUTPUT / "attempts.tsv").is_file():
                sys.exit("Missing previous calibration audit attempts.tsv")
        if mode in ("downstream", "f100"):
            for path in (OUTPUT / "factorial.tsv", Path("results/fractions.tsv"), Path("results/kinetics.tsv")):
                if not path.is_file():
                    sys.exit(f"Missing downstream input: {path}")
        if mode == "f100":
            membership = Path("reference/figure1/historical/genes.tsv")
            if not membership.is_file():
                sys.exit(f"Supply the original local Hallmark membership at {membership}")
            if hashlib.sha256(membership.read_bytes()).hexdigest() != (
                "707012d89490560028e2c9c2a2576d0a4d5ea808870dcac0b3e93090c31a6e3e"
            ):
                sys.exit("Unexpected historical Hallmark membership checksum")
            for path in ("work/refs/gencode.vM25.annotation.gtf", "work/parameters.tsv",
                         "results/stability.tsv", "results/stability_overall.tsv"):
                if not Path(path).is_file():
                    sys.exit(f"Missing F100 input: {path}")
        staged = yaml.safe_load(Path("work/upstream/config/config.yaml").read_text())
        if staged["min_end_distance"] != 10:
            sys.exit("Expected the staged 10-base mask")
        stamp = SHA256 + hashlib.sha256(Path("pixi.lock").read_bytes()).hexdigest()
        if Path("work/R/.EZbakR").read_text() != stamp:
            sys.exit("EZbakR installation stamp does not match the archive and lock")
    content = sys.stdin.buffer.read() if fixture and not archive.exists() else archive.read_bytes()
    source = verified_source(content, full=fixture and mode in ("downstream", "f100"))
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "R_DATATABLE_NUM_THREADS"):
        os.environ[name] = "1"
    destination = OUTPUT / "f100" if mode == "f100" else OUTPUT
    destination.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination) as scratch:
        os.environ["TMPDIR"] = str(Path(scratch).resolve())
        result = subprocess.run(["Rscript", "--vanilla", str(HERE / "audit.R"), scratch,
                                 "test" if fixture else "study", mode], input=source, text=True)
        if result.returncode:
            if mode == "f100" and not fixture:
                preserve_diagnostics(scratch, destination)
            sys.exit(result.returncode)
        if not fixture:
            if mode == "audit":
                (Path(scratch) / "revision.txt").write_text(
                    f"EZbakR {REVISION}\nArchive SHA-256 {SHA256}\n"
                    f"Workflow SHA-256 {hashlib.sha256(Path('workflow/multistart.R').read_bytes()).hexdigest()}\n"
                )
            for path in Path(scratch).iterdir():
                if path.is_file():
                    path.replace(destination / path.name)
            print(f"Calibration audit written to {destination}")


if __name__ == "__main__":
    main()

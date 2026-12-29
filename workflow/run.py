"""Prepare the local study and invoke the pinned Snakemake workflows."""
import csv
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time

import yaml

if __package__:
    from .ezbakr_build import ARCHIVE
else:
    from ezbakr_build import ARCHIVE

WORK = Path("work")
UP = WORK / "upstream"
CONFIG = yaml.safe_load(Path("config/pipeline.yaml").read_text())
CAP = 480_000_000_000
SUFFIXES = (".fq", ".fq.gz", ".fastq", ".fastq.gz")


def run(*args, **kwargs):
    subprocess.run(args, check=True, **kwargs)


def bounded(cap=CAP):
    """Check effective cgroup v2 memory limits, including parent slices."""
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        if line.startswith("0::"):
            root = Path("/sys/fs/cgroup")
            here = root / line[3:].lstrip("/")
            while here.is_relative_to(root):
                limit = here / "memory.max"
                if limit.exists():
                    value = limit.read_text().strip()
                    if value.isdigit() and int(value) <= cap:
                        return True
                here = here.parent
    return False


def manifest():
    with open("config/samples.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected = {(str(d), r) for d in (-2, 1, 3, 5, 7) for r in "ABC"}
    if len(rows) != 15 or {(x["day"], x["replicate"]) for x in rows} != expected:
        raise ValueError("Expected five days in each of three blocks")
    for x in rows:
        d, r = int(x["day"]), x["replicate"]
        if (x["sample"] != f"DMSO_d{max(d, 0)}_{r}" or
                x["folder"] != f"DMSO_d{abs(d)}_{r}" or float(x["tl"]) != 0.75):
            raise ValueError(x["sample"])
    return rows


def locate(root, row):
    directory = root / row["folder"]
    files = sorted(p for p in directory.glob("*") if p.name.endswith(SUFFIXES))
    if not files and not directory.exists() and row["url"]:
        return None
    if len(files) != 1:
        raise ValueError(f"{directory}: expected one single-end FASTQ, found {len(files)}. "
                         "Check the mount or merge verified lanes first.")
    path = files[0]
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        name, seq, sep, qual = [stream.readline().rstrip() for _ in range(4)]
    if (not name.startswith(b"@") or not sep.startswith(b"+") or not seq or
            len(seq) != len(qual) or re.search(rb'(/2$| 2:[YN]:)', name)):
        raise ValueError(f"Check FASTQ format and mate orientation in {path}")
    return path.resolve()


def digest(path, algorithm="sha256"):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def fetch(url, path, expected):
    path.parent.mkdir(parents=True, exist_ok=True)
    algorithm = "md5" if len(expected) == 32 else "sha256"
    if path.exists() and digest(path, algorithm) == expected:
        return
    # Retain the old partial filename so interrupted first runs can resume.
    tmp = path.with_suffix(".partial")
    if tmp.exists() and digest(tmp, algorithm) == expected:
        print(f"Recovered verified {path.name}", flush=True)
        tmp.replace(path)
        return

    for attempt in range(1, 6):
        offset = tmp.stat().st_size if tmp.exists() else 0
        print(f"{path.name}: attempt {attempt}/5, starting at byte {offset}", flush=True)
        cmd = ["curl", "-fLsS", "--connect-timeout", "30", "--speed-limit", "1",
               "--speed-time", "120"]
        if offset:
            cmd.extend(["--continue-at", "-"])
        result = subprocess.run([*cmd, "-o", tmp, url])
        # A peer can close TLS without close_notify after all bytes arrived.
        if tmp.exists() and digest(tmp, algorithm) == expected:
            tmp.replace(path)
            print(f"Verified {path.name}", flush=True)
            return
        code = result.returncode
        if code in (0, 33, 36):
            # Incorrect complete payload or server without range support.
            tmp.unlink(missing_ok=True)
        elif code not in (5, 6, 7, 16, 18, 22, 28, 35, 52, 55, 56, 92):
            result.check_returncode()
        if attempt < 5:
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Could not verify {url} after 5 attempts (curl {code}). "
                       f"Expected {algorithm} {expected}. Retry with pixi run download.")


def write_changed(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists() or path.read_text() != content:
        path.write_text(content)


def stage(root, rows, check=False):
    sources = [(x, locate(root, x)) for x in rows]
    if len({p for _, p in sources if p}) != sum(p is not None for _, p in sources):
        raise ValueError("Duplicated FASTQ path")
    paths = {}
    audit = ["sample\tsource\tsha256"]
    for x, source in sources:
        sample = x["sample"]
        print(sample, source or x["run"], flush=True)
        if check:
            continue
        if source is None:
            source = (WORK / "ena" / (x["run"] + ".fastq.gz")).resolve()
            fetch(x["url"], source, x["md5"])
        sha = digest(source)
        directory = (WORK / "reads" / sample).resolve()
        directory.mkdir(parents=True, exist_ok=True)
        target = directory / "reads.fastq.gz"
        marker = directory / ".sha256"
        if not target.exists() or not marker.exists() or marker.read_text() != sha:
            tmp = directory / "partial"
            tmp.unlink(missing_ok=True)
            if source.suffix == ".gz":
                run("gzip", "-t", source)
                tmp.symlink_to(source)
            else:
                with tmp.open("wb") as out:
                    run("gzip", "-nc", source, stdout=out)
            tmp.replace(target)
            marker.write_text(sha)
        paths[sample] = str(directory)
        audit.append(f"{sample}\t{source}\t{sha}")
    if not check:
        if len({a.split("\t")[-1] for a in audit[1:]}) != len(rows):
            raise ValueError("Identical FASTQ content in multiple libraries")
        write_changed(WORK / "inputs.tsv", "\n".join(audit) + "\n")
    return paths


def references():
    for name, md5 in CONFIG["references"].items():
        dest = (WORK / "refs" / name).resolve()
        archive = Path(str(dest) + ".gz")
        fetch(CONFIG["reference_url"] + "/" + archive.name, archive, md5)
        if not dest.exists() or dest.stat().st_mtime < archive.stat().st_mtime:
            tmp = dest.with_suffix(".partial")
            with gzip.open(archive) as inp, tmp.open("wb") as out:
                shutil.copyfileobj(inp, out)
            tmp.replace(dest)


def software():
    hashes = {
        "fastq2EZbakR": "f1aacf8280762dae5a37a466cded0bb96bd88b12627c0854a8f0108ac5194b5d",
        "EZbakR": ARCHIVE,
    }
    for name, sha in hashes.items():
        archive = WORK / (name + ".tar.gz")
        fetch(f"https://codeload.github.com/isaacvock/{name}/tar.gz/{CONFIG[name]}", archive, sha)
    base = WORK / ("fastq2EZbakR-" + CONFIG["fastq2EZbakR"])
    if not (base / ".ready").exists():
        with tarfile.open(WORK / "fastq2EZbakR.tar.gz") as tar:
            tar.extractall(WORK, filter="data")
        (base / ".ready").touch()
    UP.mkdir(exist_ok=True)
    link = UP / "workflow"
    if not link.exists():
        link.symlink_to((base / "workflow").resolve(), target_is_directory=True)
    if link.resolve() != (base / "workflow").resolve():
        raise ValueError("Upstream version changed. Use a fresh working directory.")
    lib = WORK / "R"
    lib.mkdir(exist_ok=True)
    fetch("https://bioconductor.org/packages/3.20/data/annotation/src/contrib/"
          "GenomeInfoDbData_1.2.13.tar.gz", WORK / "info.tar.gz",
          "8798e58b89d84d9fa6a85f2191704668")
    stamp = lib / ".info"
    archive = WORK / "info.tar.gz"
    version = digest(archive) + digest(Path("pixi.lock"))
    if not stamp.exists() or stamp.read_text() != version:
        run("R", "CMD", "INSTALL", "-l", lib, archive)
        stamp.write_text(version)
    return yaml.safe_load((base / "config/config.yaml").read_text())


def prepare(paths):
    cfg = software()
    cfg.update(CONFIG["upstream"])
    cfg.update(samples=paths, sra_accessions=[], genome=str((WORK / "refs/GRCm38.primary_assembly.genome.fa").resolve()),
               annotation=str((WORK / "refs/gencode.vM25.annotation.gtf").resolve()),
               indices="data/indices/star_index")
    write_changed(UP / "config/config.yaml", yaml.safe_dump(cfg, sort_keys=False))
    write_changed(WORK / "parameters.tsv", "name\tvalue\n" + "".join(
        f"{key}\t{value}\n" for key, value in CONFIG["analysis"].items()))


def backup_results():
    results = Path("results")
    if not (results / "kinetics.tsv").exists() or (results / "provenance.tsv").exists():
        return
    Path("backup").mkdir(exist_ok=True)
    saved = Path(tempfile.mkdtemp(prefix="before-native-",dir="backup"))
    for path in results.iterdir():
        if path.is_file():
            shutil.copy2(path,saved / path.name)
    print(f"Previous analysis tables saved in {saved}", flush=True)


def check_downstream_inputs():
    staged = yaml.safe_load((UP / "config/config.yaml").read_text())
    expected = {"min_end_distance": 10, "PE": False, "strandedness": "forward"}
    if any(staged.get(key) != value or CONFIG["upstream"].get(key) != value
           for key, value in expected.items()):
        raise ValueError("Expected a 10-base end mask and forward single-end libraries")
    if set(staged["samples"]) != {row["sample"] for row in manifest()}:
        raise ValueError("Staged samples differ from the study manifest")
    if digest(WORK / "EZbakR.tar.gz") != ARCHIVE:
        raise ValueError("Unexpected EZbakR archive checksum")


def main(action, dry_run=False):
    rows = manifest()
    root = Path(os.environ.get("FASTQ_ROOT", "data/fastq_by_sample")).resolve()
    if action not in {"check", "download", "preprocess", "all", "downstream"}:
        sys.exit("Unknown action")
    if dry_run and action!="downstream":
        sys.exit("--dry-run is available for downstream only")
    if action!="downstream" and not root.is_dir():
        sys.exit("Set FASTQ_ROOT to your fastq_by_sample directory")
    if action == "check":
        stage(root, rows, check=True)
        return
    physical = next(int(line.split()[1])*1024 for line in Path("/proc/meminfo").read_text().splitlines()
                    if line.startswith("MemTotal:"))
    cap = min(CAP,physical//2)
    if not bounded(cap):
        if os.getenv("ADIPO_SCOPED") or not shutil.which("systemd-run"):
            sys.exit(f"A cgroup v2 memory.max of {cap} bytes or less is required.")
        os.environ["ADIPO_SCOPED"] = "1"
        run("systemd-run", "--user", "--scope", "-p", f"MemoryMax={cap}",
            sys.executable, __file__, action, *(["--dry-run"] if dry_run else []))
        return
    os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
                      CONDA_CHANNEL_PRIORITY="strict")
    budget = str(min(440000,cap*11//12//1000000))
    common = ["snakemake", "--cores", str(min(96,CONFIG["cores"])), "--rerun-incomplete",
              "--latency-wait", "120", "--default-resources", "mem_mb=24000"]
    resources = ["--resources", f"mem_mb={budget}"]
    if action=="downstream":
        check_downstream_inputs()
        if not dry_run:
            backup_results()
        run(*common, *resources, *(["--dry-run"] if dry_run else []),
            "--allowed-rules", "native_build", "genes", "models", "report", "--", "report")
        return
    paths = stage(root, rows)
    references()
    prepare(paths)
    if action == "download":
        return
    run(*common, "--use-conda", "--conda-frontend", "conda",
        "--set-threads", "align=16", "merge_features_and_muts=8",
        *resources, f"alignment_slots={CONFIG['alignments']}", "--set-resources",
        "align:alignment_slots=1", "align:mem_mb=96000", "index:mem_mb=120000", "merge_features_and_muts:mem_mb=64000",
        "--", "all", cwd=UP)
    if action == "all":
        backup_results()
        run(*common, *resources, "--", "all")


if __name__ == "__main__":
    if sys.argv[2:] not in ([],["--dry-run"]):
        sys.exit("Expected an action and optional --dry-run")
    main(sys.argv[1],sys.argv[2:]==["--dry-run"])

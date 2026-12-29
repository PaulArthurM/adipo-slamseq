"""Validate an isolated native EZbakR install against completed F100 outputs."""
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from workflow import ezbakr_build
from analysis.sensitivity.calibration_audit.run import enforce_limit, preserve_diagnostics

OUTPUT = Path("results/qc/patched_ezbakr")
REFERENCE = Path("results/qc/calibration_audit/f100")
CB = Path("work/upstream/results/cB/cB.csv.gz")


def check_inputs():
    config = yaml.safe_load(Path("work/upstream/config/config.yaml").read_text())
    configured = yaml.safe_load(Path("config/pipeline.yaml").read_text())["upstream"]
    if config["min_end_distance"] != 10 or configured["min_end_distance"] != 10:
        raise ValueError("Expected the staged 10-base end mask")
    if config["PE"] or config["strandedness"] != "forward":
        raise ValueError("Expected single-end forward libraries")
    names = ["calibration.tsv", "downstream_dropout.tsv", "support.tsv.gz", "eligibility.tsv.gz",
             "stability.tsv.gz", "stability_overall.tsv.gz", "hallmark_genes.tsv.gz",
             "hallmark_medians.tsv", "hallmark_interaction.tsv", "hallmark_series.tsv", "adipoq.tsv"]
    names.extend(f"downstream_{stage}_{kind}.tsv.gz"
                 for stage in ("raw", "adjusted") for kind in ("fractions", "kinetics"))
    for path in [CB, Path("work/parameters.tsv"), *(REFERENCE / name for name in names)]:
        if not path.is_file():
            raise FileNotFoundError(f"Missing validation input: {path}")


def check_saved(directory):
    names = ["build.tsv", "validation.tsv", "mutation_rates.tsv", "dropout.tsv"]
    names.extend(f"{stage}_{kind}.tsv.gz"
                 for stage in ("raw", "adjusted") for kind in ("fractions", "kinetics"))
    for name in names:
        if not (directory / name).is_file():
            raise FileNotFoundError(f"Missing saved native output: {directory / name}")


def archive_review(scratch, saved, fixture):
    # Only compact summaries and selected gene-level changes enter the archive.
    report = scratch / "review"
    report.mkdir()
    for file in scratch.glob("*.tsv"):
        file.replace(report / file.name)
    for name in ("validation.tsv", "build.tsv", "stability_keys.tsv", "omnibus_keys.tsv"):
        path = saved / name
        if path.is_file():
            (report / f"strict_{name}").write_bytes(path.read_bytes())
    archive = scratch / "concordance.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        for file in sorted(report.iterdir()):
            tar.add(file, arcname=file.name)
    if fixture:
        with tarfile.open(archive) as tar:
            assert tar.extractfile("strict_validation.tsv").read() == (saved / "validation.tsv").read_bytes()
            assert all(name.endswith(".tsv") for name in tar.getnames())
    else:
        dest = OUTPUT / f"concordance-{scratch.name}.tar.gz"
        archive.replace(dest)
        print(f"Biological concordance archive: {dest}")


def main():
    os.chdir(ROOT)
    args = sys.argv[1:]
    fixture = "--test" in args
    args = [arg for arg in args if arg!="--test"]
    concordance = bool(args) and args[0]=="--concordance"
    if args and (not concordance or len(args)>2 or (fixture and len(args)>1)):
        sys.exit("Usage: run.py [--test] [--concordance [saved_directory]]")
    saved = Path(args[1]) if len(args)==2 else OUTPUT / "failed-0ajiw6bc"
    if not fixture:
        enforce_limit()
        check_inputs()
        if concordance:
            check_saved(saved)
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "R_DATATABLE_NUM_THREADS"):
        os.environ[name] = "1"
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUTPUT) as tmp:
        scratch = Path(tmp).resolve()
        os.environ["TMPDIR"] = str(scratch)
        archive = Path("work/EZbakR.tar.gz")
        if fixture and not archive.exists():
            archive = scratch / "EZbakR.tar.gz"
            archive.write_bytes(sys.stdin.buffer.read())
        library = scratch / "library"
        ezbakr_build.install(archive, library)
        reference, cb = REFERENCE, CB
        if fixture:
            # The test harness creates the independent reference in a separate
            # process. The candidate process always takes the same native path.
            from fixture import make_reference
            reference = scratch / "reference"
            cb = make_reference(archive, reference)
        inputs = [str(library), ezbakr_build.REVISION, str(scratch),
                  str(cb), str(reference), "test" if fixture else "study"]
        if fixture and concordance:
            saved = scratch / "saved"
            saved.mkdir()
            baseline = inputs.copy()
            baseline[2] = str(saved)
            subprocess.run(["Rscript", "--vanilla", str(HERE / "validate.R"), *baseline],check=True)
            subprocess.run(["Rscript", "--vanilla", str(HERE / "test_concordance.R"),
                            str(reference), "prepare"],check=True)
        script = "concordance.R" if concordance else "validate.R"
        if concordance:
            inputs.append(str(saved))
        result = subprocess.run(["Rscript", "--vanilla", str(HERE / script), *inputs])
        if result.returncode:
            if not fixture:
                preserve_diagnostics(scratch, OUTPUT)
            sys.exit(result.returncode)
        if concordance:
            if fixture:
                subprocess.run(["Rscript", "--vanilla", str(HERE / "test_concordance.R"),
                                str(scratch), "check"],check=True)
            archive_review(scratch,saved,fixture)
        elif not fixture:
            for file in scratch.glob("*.tsv*"):
                file.replace(OUTPUT / file.name)
            print(f"Patched EZbakR validation saved in {OUTPUT}")


if __name__ == "__main__":
    main()

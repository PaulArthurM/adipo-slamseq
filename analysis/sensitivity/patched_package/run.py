"""Validate an isolated native EZbakR install against completed F100 outputs."""
import os
from pathlib import Path
import subprocess
import sys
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


def main():
    os.chdir(ROOT)
    fixture = sys.argv[1:] == ["--test"]
    if not fixture and sys.argv[1:]:
        sys.exit("Usage: run.py [--test]")
    if not fixture:
        enforce_limit()
        check_inputs()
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
        result = subprocess.run(["Rscript", "--vanilla", str(HERE / "validate.R"),
                                 str(library), ezbakr_build.REVISION, str(scratch),
                                 str(cb), str(reference), "test" if fixture else "study"])
        if result.returncode:
            if not fixture:
                preserve_diagnostics(scratch, OUTPUT)
            sys.exit(result.returncode)
        if not fixture:
            for file in scratch.glob("*.tsv*"):
                file.replace(OUTPUT / file.name)
            print(f"Patched EZbakR validation saved in {OUTPUT}")


if __name__ == "__main__":
    main()

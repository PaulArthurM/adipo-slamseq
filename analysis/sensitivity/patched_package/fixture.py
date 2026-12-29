"""Synthetic test inputs only. Never imported by the study run."""
import subprocess
from pathlib import Path

from analysis.sensitivity.calibration_audit.run import verified_source


def make_reference(archive, directory):
    directory.mkdir()
    script = Path("analysis/sensitivity/calibration_audit/audit.R")
    subprocess.run(["Rscript", "--vanilla", str(script), str(directory), "test", "f100",
                    "export-fixture"], input=verified_source(archive.read_bytes(), full=True),
                   text=True, check=True)
    return directory / "fixture.csv.gz"

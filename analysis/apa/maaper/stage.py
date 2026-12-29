"""Stage complete outputs on the destination filesystem and retain previous versions."""
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from run import HERE, CFG, PAS, digest


def publish(action, destinations):
    parent = destinations[0].parent
    parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=parent) as temp:
        staged = [Path(temp) / path.name for path in destinations]
        for path in staged:
            path.mkdir()
        if action == "fit":
            if digest(PAS) != CFG["pas_sha256"]:
                raise ValueError("PAS checksum mismatch")
        scripts = {"fit": "run_maaper.R", "summarize": "summarize.R", "figure": "figure2.R"}
        subprocess.run(["Rscript", "--vanilla", HERE / scripts[action], *staged], check=True)
        if action == "fit":
            for name in ("gtf.rds", "density_train.rds", "result.rds", "gene.txt", "pas.txt"):
                if not (staged[0] / name).stat().st_size:
                    raise ValueError(f"Empty native output: {name}")
        for source, target in zip(staged, destinations):
            if target.exists():
                backup = Path("backup/maaper") / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%f")
                backup.mkdir(parents=True)
                target.rename(backup / target.name)
            os.replace(source, target)


if __name__ == "__main__":
    publish(sys.argv[1], list(map(Path, sys.argv[2:])))

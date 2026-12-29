"""Build the verified convergence variant in a new, isolated R library."""
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

import yaml

REVISION = "9323b0a7fd82c02e030a464ae4b8997b97ac2531"
ARCHIVE = "60c3f713d28fe8ce7f241c57f0c518abde12fe7482035fb5490acbc81b8a0a75"
ORIGINAL = "9161e641cc5c9c12b89f9a2493f9fb089d3a36817aff96e45b6ef2733d934ae6"
PATCH = "2dfbe0907235d0f36f859f15e0f012e066d0dbdaf6172b39b05d4fcf73dd2751"
PATCHED = "4c684f5940554e00a8e5bbb06ae2e1c6445555f6935bc1488ab1aa4f65da2d15"
PATCH_FILE = Path(__file__).with_name("ezbakr-factr.diff")


def verify(path, expected):
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {path}: {actual} != {expected}")


def apply_optimizer_patch(root):
    """Apply only to the verified, freshly extracted package tree."""
    root = root.resolve()
    source = root / "R/Fractions.R"
    verify(source, ORIGINAL)
    # Ignore inherited repository overrides and stop discovery before Git
    # reaches the project, even when the build directory is nested in it.
    env = {key: value for key, value in os.environ.items() if not key.startswith("GIT_")}
    env.update(GIT_CEILING_DIRECTORIES=str(root.parent),
               GIT_CONFIG_NOSYSTEM="1", GIT_CONFIG_GLOBAL=os.devnull)
    subprocess.run(["git", "apply", "-p1", "--whitespace=error", str(PATCH_FILE.resolve())],
                   cwd=root, env=env, check=True, stdin=subprocess.DEVNULL)
    verify(source, PATCHED)
    return source


def install(archive, library):
    """Return the verified source path and install only into a fresh library."""
    config = yaml.safe_load(Path("config/pipeline.yaml").read_text())
    if config["EZbakR"] != REVISION or float(config["EZbakR_factr"]) != 1e4:
        raise ValueError("Optimizer patch is specific to the pinned EZbakR revision")
    verify(archive, ARCHIVE)
    verify(PATCH_FILE, PATCH)
    library.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(dir=library.parent) as scratch:
        with tarfile.open(archive) as tar:
            tar.extractall(scratch, filter="data")
        root = Path(scratch) / f"EZbakR-{REVISION}"
        source = apply_optimizer_patch(root)
        subprocess.run(["R", "CMD", "INSTALL", "-l", str(library.resolve()), str(root)],
                       check=True)
        # A local archive install has no RemoteSha. Retain the checked source
        # for a read-only comparison with the installed function at load time.
        checked = library / "Fractions.R"
        checked.write_bytes(source.read_bytes())
    stamp = dict(revision=REVISION, factr="1e4", archive_sha256=ARCHIVE, original_sha256=ORIGINAL,
                 patch_sha256=PATCH, patched_sha256=PATCHED,
                 lock_sha256=hashlib.sha256(Path("pixi.lock").read_bytes()).hexdigest())
    (library / "build.tsv").write_text("field\tvalue\n" + "".join(
        f"{name}\t{value}\n" for name, value in stamp.items()))
    return checked


if __name__ == "__main__":
    install(Path(sys.argv[1]), Path(sys.argv[2]))

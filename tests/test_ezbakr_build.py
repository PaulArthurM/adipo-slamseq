import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from workflow import ezbakr_build as build


class VerifiedBuild(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.archive = self.root / "EZbakR.tar.gz"
        self.archive.write_bytes(b"invalid archive")
        self.library = self.root / "library"

    def test_archive_mismatch_prevents_install(self):
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            build.install(self.archive, self.library)
        self.assertFalse(self.library.exists())

    def test_patch_mismatch_prevents_install(self):
        changed = self.root / "changed.diff"
        changed.write_bytes(build.PATCH_FILE.read_bytes() + b"\n")
        with patch.object(build, "PATCH_FILE", changed), patch.object(
                build, "ARCHIVE", hashlib.sha256(self.archive.read_bytes()).hexdigest()):
            with self.assertRaisesRegex(ValueError, "changed.diff"):
                build.install(self.archive, self.library)
        self.assertFalse(self.library.exists())

    def test_checked_patch_is_one_convergence_argument(self):
        build.verify(build.PATCH_FILE, build.PATCH)
        added = [line.strip() for line in build.PATCH_FILE.read_text().splitlines()
                 if line.startswith("+") and not line.startswith("+++")]
        self.assertEqual(added, ["+                        control = list(factr = 1e4),"])

    def test_existing_library_is_never_replaced(self):
        self.library.mkdir()
        with patch.object(build, "ARCHIVE", hashlib.sha256(self.archive.read_bytes()).hexdigest()):
            with self.assertRaises(FileExistsError):
                build.install(self.archive, self.library)

    def test_git_apply_is_isolated_inside_a_parent_repository(self):
        # Only the temporary repository has an index in this test.
        def git(*args):
            return subprocess.check_output(["git", *args], cwd=self.root)

        git("init", "-q")
        sentinel = self.root / "R/Fractions.R"
        sentinel.parent.mkdir()
        sentinel.write_text("parent repository sentinel\n")
        git("add", "--", "R/Fractions.R")
        index = self.root / ".git/index"
        # Use a small fixture with the exact hunk at its original line.
        root = self.root / "scratch" / "extracted"
        source = root / "R/Fractions.R"
        source.parent.mkdir(parents=True)
        before = (b"\n" * 2569 +
                  b"    fit <- stats::optim(par = init, fn = fn_3d,\n"
                  b"                        hessian = TRUE,\n"
                  b'                        method = "L-BFGS-B", lower = lower_bound, upper = upper_bound)\n')
        after = before.replace(b"                        method =",
                               b"                        control = list(factr = 1e4),\n"
                               b"                        method =")
        source.write_bytes(before)
        original_status = git("status", "--porcelain")
        original_index = index.read_bytes()
        inherited = {"GIT_DIR": str(self.root / ".git"), "GIT_WORK_TREE": str(self.root),
                     "GIT_INDEX_FILE": str(index)}
        with patch.dict(os.environ, inherited), patch.multiple(
                build, ORIGINAL=hashlib.sha256(before).hexdigest(),
                PATCHED=hashlib.sha256(after).hexdigest()):
            build.apply_optimizer_patch(root)
            self.assertEqual(source.read_bytes(), after)
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                build.apply_optimizer_patch(root)
        self.assertEqual(index.read_bytes(), original_index)
        self.assertEqual(sentinel.read_text(), "parent repository sentinel\n")
        self.assertEqual(git("status", "--porcelain"), original_status)

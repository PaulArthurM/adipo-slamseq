import hashlib
from pathlib import Path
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

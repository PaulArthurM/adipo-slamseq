import hashlib
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from workflow.run import fetch


class Downloads(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.archive = Path(directory.name) / "genome.fa.gz"
        self.partial = self.archive.with_suffix(".partial")
        self.data = b"complete genome"
        self.md5 = hashlib.md5(self.data).hexdigest()

    def download(self):
        fetch("https://example.org/genome.fa.gz", self.archive, self.md5)
        self.assertEqual(self.archive.read_bytes(), self.data)
        self.assertFalse(self.partial.exists())

    @patch("workflow.run.subprocess.run")
    def test_complete_partial_needs_no_network(self, curl):
        self.partial.write_bytes(self.data)
        self.download()
        curl.assert_not_called()

    @patch("workflow.run.time.sleep")
    @patch("workflow.run.subprocess.run")
    def test_interrupted_then_tls_eof(self, curl, sleep):
        def transfer(cmd):
            if "--continue-at" in cmd:
                self.assertEqual(self.partial.read_bytes(), self.data[:4])
                self.partial.write_bytes(self.data)
            else:
                self.partial.write_bytes(self.data[:4])
            return subprocess.CompletedProcess(cmd, 56)
        curl.side_effect = transfer
        self.download()
        self.assertEqual(curl.call_count, 2)

    @patch("workflow.run.time.sleep")
    @patch("workflow.run.subprocess.run")
    def test_server_refuses_ranges(self, curl, sleep):
        self.partial.write_bytes(b"old")
        def transfer(cmd):
            if "--continue-at" in cmd:
                return subprocess.CompletedProcess(cmd, 33)
            self.partial.write_bytes(self.data)
            return subprocess.CompletedProcess(cmd, 0)
        curl.side_effect = transfer
        self.download()
        self.assertEqual(curl.call_count, 2)

    @patch("workflow.run.time.sleep")
    @patch("workflow.run.subprocess.run")
    def test_corrupt_data_never_promoted(self, curl, sleep):
        def transfer(cmd):
            self.partial.write_bytes(b"wrong")
            return subprocess.CompletedProcess(cmd, 0)
        curl.side_effect = transfer
        with self.assertRaises(RuntimeError):
            self.download()
        self.assertFalse(self.archive.exists())

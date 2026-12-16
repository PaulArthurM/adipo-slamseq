import tempfile
import unittest
from pathlib import Path

from workflow.run import locate, manifest


class Study(unittest.TestCase):
    def test_manifest(self):
        rows = manifest()
        self.assertEqual(len(rows), 15)
        self.assertEqual([x["library"] for x in rows if not x["url"]],
                         ["PRCH319", "PRCH329", "PRCH339"])
        self.assertEqual(len({x["md5"] for x in rows if x["url"]}), 12)
        self.assertEqual(rows[0]["folder"], "DMSO_d2_A")
        self.assertEqual(rows[0]["sample"], "DMSO_d0_A")

    def test_local_preference_and_failures(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            row = manifest()[0]
            self.assertIsNone(locate(root, row))
            with self.assertRaises(ValueError):
                locate(root, manifest()[3])
            directory = root / row["folder"]
            directory.mkdir()
            path = directory / "lane.fq"
            path.write_text("@r\nACGT\n+\nIIII\n")
            self.assertEqual(locate(root, row), path.resolve())
            (directory / "second.fq").touch()
            with self.assertRaises(ValueError):
                locate(root, row)

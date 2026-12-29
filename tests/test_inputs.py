import tempfile
import unittest
from unittest.mock import patch
from pathlib import Path

from workflow.run import locate, manifest, main


class Study(unittest.TestCase):
    def test_downstream_dry_run_excludes_upstream_and_apa(self):
        with patch("workflow.run.bounded",return_value=True), \
                patch("workflow.run.Path.read_text",return_value="MemTotal: 1000000000 kB"), \
                patch("workflow.run.run") as launch, patch("workflow.run.backup_results") as backup, \
                patch("workflow.run.check_downstream_inputs") as check, \
                patch("workflow.run.stage") as stage, patch("workflow.run.prepare") as prepare:
            main("downstream", dry_run=True)
        backup.assert_not_called()
        check.assert_called_once()
        stage.assert_not_called()
        prepare.assert_not_called()
        launch.assert_called_once()
        command = launch.call_args.args
        self.assertIn("--dry-run",command)
        self.assertIn("mem_mb=440000",command)
        self.assertEqual(command[command.index("--allowed-rules")+1:],
                         ("native_build","genes","models","report","--","report"))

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

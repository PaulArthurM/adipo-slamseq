"""Exercise launcher startup without requiring server inputs or a systemd session."""
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[2]
LAUNCHER = HERE / "run.py"
sys.path.insert(0, str(HERE))


class LauncherTests(unittest.TestCase):
    def test_entry_points_from_both_directories(self):
        tasks = [
            ["test"], ["check"], ["pilot", "--dry-run"], ["pilot"], ["figure"], ["qc"],
            ["exploratory"], ["exploratory-coverage"], ["exploratory-diagnostics"]
        ]
        for cwd in (ROOT, HERE):
            for args in tasks:
                with self.subTest(cwd=cwd, args=args):
                    result = subprocess.run(
                        [sys.executable, LAUNCHER.relative_to(cwd), *args, "--help"],
                        cwd=cwd, capture_output=True, text=True,
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertIn("usage: run.py", result.stdout)

    def test_scope_reexecution(self):
        import run

        args = ["run.py", "pilot", "--dry-run"]
        execute = subprocess.run

        def simulate_scope(command, **kwargs):
            # Run the exact Python child under the inherited environment, stopping
            # at argument parsing because a real cgroup is unavailable on macOS.
            child = execute([*command[5:], "--help"], capture_output=True, text=True, **kwargs)
            self.assertIn("usage: run.py", child.stdout)

        with patch.dict(os.environ, {"PIXI_ENVIRONMENT_NAME": "default",
                                     "CONDA_PREFIX": str(HERE / ".pixi/envs/default")}), \
                patch.object(sys, "argv", args), \
                patch.object(subprocess, "run", side_effect=simulate_scope) as launch:
            prefix, path = os.environ["CONDA_PREFIX"], os.environ["PATH"]
            run.enter_scope(12345)
            launch.assert_called_once_with(
                ["systemd-run", "--user", "--scope", "-p", "MemoryMax=12345",
                 sys.executable, LAUNCHER, *args[1:]], cwd=ROOT, check=True,
            )
            self.assertEqual(os.environ["MAAPER_SCOPED"], "1")
            self.assertEqual(os.environ["CONDA_PREFIX"], prefix)
            self.assertEqual(os.environ["PATH"], path)


if __name__ == "__main__":
    unittest.main()

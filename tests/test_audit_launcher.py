from pathlib import Path
import sys
import unittest
from unittest.mock import patch

from analysis.sensitivity.calibration_audit import run


class AuditLauncher(unittest.TestCase):
    def test_systemd_restarts_calling_script_with_arguments(self):
        def read(path):
            if path.name == "meminfo":
                return "MemTotal: 1000000 kB\n"
            return "0::/user.slice\n"

        for script, args in (("patched_package", ["--concordance", "failed-run"]),
                             ("calibration_audit", ["--f100"])):
            entry = Path("analysis/sensitivity") / script / "run.py"
            with self.subTest(script=script), patch.object(sys, "platform", "linux"), \
                    patch.object(sys, "argv", [str(entry), *args]), \
                    patch.dict("os.environ", {}, clear=True), \
                    patch.object(Path, "read_text", read), patch.object(Path, "exists", return_value=False), \
                    patch("os.execvp") as execute:
                run.enforce_limit()
                execute.assert_called_once_with("systemd-run", [
                    "systemd-run", "--user", "--scope", "-p", "MemoryMax=512000000",
                    sys.executable, str(entry.resolve()), *args
                ])

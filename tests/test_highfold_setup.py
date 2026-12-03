import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


APP = Path(__file__).resolve().parents[1]


class HighFoldSetupTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.home = Path(tmp.name)
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("HIGHFOLD2_")}
        self.env.update(HOME=str(self.home), PYTHON_BIN=sys.executable)
        self.site = self.home / ".config/peptide-md-builder/site.env"
        subprocess.run(["bash", "deploy/workstation.sh", "configure"], cwd=APP, env=self.env,
                       capture_output=True, check=True)
        self.before = self.site.read_bytes()

    def enable(self, *args):
        return subprocess.run(["bash", "deploy/enable_highfold2_cpu.sh", *args],
                              cwd=APP, env=self.env, text=True, capture_output=True)

    def test_missing_install_leaves_site_unchanged(self):
        result = self.enable()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("prediction.py", result.stderr)
        self.assertEqual(self.site.read_bytes(), self.before)

    def test_check_configure_and_reconfigure(self):
        # Exercise the deployment wiring without installing model weights or running a prediction.
        directory = self.home / "Data/HighFold2"
        python = directory / "conda/highfold2/bin/python3"
        python.parent.mkdir(parents=True)
        python.symlink_to(sys.executable)
        (directory / "prediction.py").write_text("print('--flag-cyclic-peptide --flag-nc')")
        (directory / "jax.py").write_text(
            "import os\nfrom types import SimpleNamespace\n"
            "def local_devices():\n"
            "    assert os.environ['CUDA_VISIBLE_DEVICES'] == ''\n"
            "    return [SimpleNamespace(platform='cpu')]\n"
        )
        result = self.enable("--check-only")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.site.read_bytes(), self.before)
        for _ in range(2):
            result = self.enable()
            self.assertEqual(result.returncode, 0, result.stderr)
        configured = self.site.read_bytes()
        self.assertTrue(configured.startswith(self.before))
        self.assertEqual(configured.count(b"HIGHFOLD2_DIR="), 1)
        self.assertEqual(configured.count(b"HIGHFOLD2_PYTHON="), 1)
        self.assertEqual(self.site.stat().st_mode & 0o777, 0o600)

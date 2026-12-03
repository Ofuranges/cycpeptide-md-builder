#!/usr/bin/env bash
# Run from the installed application's root or from its deploy/ directory.
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd -P)
if [[ -f "$PWD/server.py" && -f "$PWD/deploy/workstation.sh" ]]; then
    app=$PWD
elif [[ -f "$here/../deploy/workstation.sh" ]]; then
    app=$here/..
else
    echo 'First cd to the installed peptide-md-builder directory.' >&2
    exit 1
fi
cd "$app"
site="$HOME/.config/peptide-md-builder/site.env"
[[ -f "$site" ]] || { echo "Missing workstation config: $site" >&2; exit 1; }
if [[ $# -ne 0 && ( $# -ne 1 || $1 != --check-only ) ]]; then
    echo "Usage: bash enable_highfold2_cpu.sh [--check-only]" >&2; exit 2
fi
# Explicit overrides take precedence over the last saved configuration.
dir_override=${HIGHFOLD2_DIR:-}
py_override=${HIGHFOLD2_PYTHON:-}
set -a
source "$site"
set +a
dir=${dir_override:-${HIGHFOLD2_DIR:-$HOME/Data/HighFold2}}
py=${py_override:-${HIGHFOLD2_PYTHON:-$dir/conda/highfold2/bin/python3}}

"$PYTHON_BIN" - "$dir" "$py" "$site" "${1:-}" <<'PY'
import os
import re
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

import server

directory, python, site = (Path(value).expanduser().absolute() for value in sys.argv[1:4])
prediction = directory / "prediction.py"
if not prediction.is_file():
    sys.exit(f"Missing: {prediction}. Set HIGHFOLD2_DIR to the existing HighFold2 checkout. Config unchanged.")
if not python.is_file() or not os.access(python, os.X_OK):
    sys.exit(f"Missing or non-executable: {python}. Set HIGHFOLD2_PYTHON to the existing environment's Python. Config unchanged.")
# Match the service's actual prediction subprocess, including its conda environment.
env = server.activated_highfold_env(python)
env["CUDA_VISIBLE_DEVICES"] = ""
env.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")
def run(*args):
    try:
        p = subprocess.run([str(python), *args], cwd=directory, env=env, text=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    except (OSError, subprocess.TimeoutExpired) as exc:
        sys.exit(f"HighFold2 check failed: {exc}. Config unchanged.")
    if p.returncode:
        sys.exit(f"HighFold2 check failed (exit {p.returncode}); config unchanged.\n{p.stdout[-4000:]}")
    return p.stdout

print(f"Checking {prediction} with {python}", flush=True)
help_text = run(str(prediction), "--help")
if not all(flag in help_text for flag in ("--flag-cyclic-peptide", "--flag-nc")):
    sys.exit("prediction.py lacks the cyclic CLI options the web app requires. Config unchanged.")
devices = run("-c", "import jax; d = jax.local_devices(); print(d); "
              "raise SystemExit(0 if d and all(x.platform == 'cpu' for x in d) else 1)")
print("HighFold2 CLI OK; JAX CPU check:", devices.strip())
if sys.argv[4] == "--check-only":
    sys.exit(0)
source = site.read_text()
settings = {"HIGHFOLD2_DIR": str(directory), "HIGHFOLD2_PYTHON": str(python)}
unchanged = [line for line in source.splitlines(keepends=True)
             if not re.match(r"^\s*(?:export\s+)?(?:HIGHFOLD2_DIR|HIGHFOLD2_PYTHON)=", line)]
new = "".join(unchanged)
if new and not new.endswith("\n"):
    new += "\n"
new += "".join(f"{key}={shlex.quote(value)}\n" for key, value in settings.items())
if new != source:
    with tempfile.NamedTemporaryFile(mode="w", dir=site.parent, delete=False) as f:
        f.write(new)
    os.replace(f.name, site)
print("Configured in", site)
print("When no website build is running: systemctl --user restart peptide-md-builder-lab.service")
PY

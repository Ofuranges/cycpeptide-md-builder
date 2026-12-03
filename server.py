#!/usr/bin/env python3
from __future__ import annotations

import base64
import hmac
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import unquote, urlsplit

import link_access


APP_DIR = Path(__file__).resolve().parent
BUNDLED = Path(os.environ.get("PEPTIDE_MD_RESOURCES", APP_DIR / "bundled")).expanduser().resolve()
SCRIPTS = APP_DIR / "bundled" / "scripts"
DPPG_SCRIPTS = SCRIPTS / "dppg"
MEMBRANE_TEMPLATES = {
    "pope_popg_3_1": {
        "label": "POPE:POPG 3:1",
        "path": BUNDLED / "templates" / "memb_gromacs",
        "linear_script": SCRIPTS / "auto_build_linear_md.py",
        "headtail_script": SCRIPTS / "auto_build_headtail_md.py",
        "disulfide_script": SCRIPTS / "auto_build_md.py",
    },
    "dppg": {
        "label": "DPPG",
        "path": BUNDLED / "templates" / "memb_gromacs_dppg",
        "linear_script": DPPG_SCRIPTS / "auto_build_linear_md.py",
        "headtail_script": DPPG_SCRIPTS / "auto_build_headtail_md.py",
        "disulfide_script": None,
    },
}
DEFAULT_MEMBRANE_TEMPLATE = "pope_popg_3_1"
FORCEFIELD = BUNDLED / "forcefields" / "charmm36-jul2022.ff"
SPECBOND = BUNDLED / "specbond" / "specbond.dat"
BUNDLED_GROMACS = BUNDLED / "memb_gromacs"
STATE = Path(os.environ.get("PEPTIDE_MD_STATE", Path.home() / ".local/share/peptide-md-builder")).expanduser().resolve()
LINK_ORIGIN = os.environ.get("PEPTIDE_MD_LINK_URL", "")
if LINK_ORIGIN:
    STATE = STATE / "link-visitors"
DOWNLOADS = STATE / "downloads"
DEFAULT_OUTPUT_ROOT = STATE / "generated_systems"
DEFAULT_HIGHFOLD2_DIR = Path(os.environ.get("HIGHFOLD2_DIR", BUNDLED / "highfold2"))
DEFAULT_HIGHFOLD2_PYTHON = Path(os.environ.get("HIGHFOLD2_PYTHON", DEFAULT_HIGHFOLD2_DIR / "bin/python3"))
PASSWORD_FILE = Path(os.environ.get("PEPTIDE_MD_PASSWORD_FILE", Path.home() / ".config/peptide-md-builder/password")).expanduser()
ALLOW_SLURM = not LINK_ORIGIN and os.environ.get("PEPTIDE_MD_ALLOW_SLURM", "0") == "1"
MAX_UPLOAD = 16 * 1024 * 1024
BUILD_SLOT = threading.BoundedSemaphore(1)

AA3_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "HID": "H",
    "HIE": "H",
    "HIP": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

AA_RESNAMES = set(AA3_TO_1) | {"CYX", "CYS2"}
ION_RESNAMES = {"POT", "CLA", "SOD", "NA", "K", "CL"}
WATER_RESNAMES = {"TIP3", "SOL", "WAT", "HOH", "H2O"}


def sanitize_name(value: str, fallback: str = "peptide_job") -> str:
    value = Path(value or fallback).stem
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("._-")
    return value[:80] or fallback


def parse_bool(value: str | None) -> bool:
    return str(value or "").lower() in {"1", "true", "yes", "on"}


def parse_float(value: str | None, default: float) -> float:
    try:
        return float(value) if value not in (None, "") else default
    except ValueError:
        return default


def parse_optional_float(value: str | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def parse_int(value: str | None, default: int, minimum: int, maximum: int) -> int:
    try:
        parsed = int(float(value)) if value not in (None, "") else default
    except ValueError:
        parsed = default
    return max(minimum, min(maximum, parsed))


def resolve_highfold2(highfold_dir: str | None, highfold_python: str | None) -> dict:
    directory = Path(highfold_dir or DEFAULT_HIGHFOLD2_DIR).expanduser()
    python = Path(highfold_python or DEFAULT_HIGHFOLD2_PYTHON).expanduser()
    prediction = directory / "prediction.py"
    return {
        "dir": directory,
        "python": python,
        "prediction": prediction,
        "found": python.is_file() and os.access(python, os.X_OK) and prediction.is_file(),
    }


def activated_highfold_env(highfold_python: Path) -> dict:
    env = os.environ.copy()
    env_bin = highfold_python.parent
    env_prefix = env_bin.parent
    env["PATH"] = f"{env_bin}{os.pathsep}{env.get('PATH', '')}"
    env["CONDA_PREFIX"] = str(env_prefix)
    env["CONDA_DEFAULT_ENV"] = env_prefix.name
    env["PYTHONNOUSERSITE"] = "1"
    if (env_prefix / "dat" / "leap").exists():
        env["AMBERHOME"] = str(env_prefix)
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    return env


def bundled_gromacs_candidates() -> list[Path]:
    return [
        BUNDLED_GROMACS / "bin" / "gmx_mpi",
        BUNDLED_GROMACS / "bin" / "gmx",
        BUNDLED_GROMACS / "bin" / "gmx_mpi_d",
        BUNDLED_GROMACS / "bin" / "gmx_d",
    ]


def resolve_gmx_binary(requested: str | None = None) -> tuple[str, str | None]:
    requested = (requested or "").strip()
    env_gmx = os.environ.get("GMX", "").strip()

    explicit_candidates = []
    if requested and ("/" in requested or requested not in {"gmx", "gmx_mpi"}):
        explicit_candidates.append(Path(requested).expanduser())
    if env_gmx:
        explicit_candidates.append(Path(env_gmx).expanduser())

    for candidate in explicit_candidates:
        if candidate.exists():
            return str(candidate.resolve()), "explicit"
        located = shutil.which(str(candidate))
        if located:
            return located, "explicit"

    for candidate in bundled_gromacs_candidates():
        if candidate.exists():
            return str(candidate.resolve()), "bundled"

    binary_name = requested or env_gmx or "gmx_mpi"
    located = shutil.which(binary_name)
    if located:
        return located, "path"
    return binary_name, None


def resource_status(gmx: str | None = None) -> dict:
    required_scripts = [
        "auto_build_linear_md.py",
        "auto_build_headtail_md.py",
        "auto_build_md.py",
        "ions.mdp",
        "rerun_20ns.mdp",
        "run_md.sh",
        "run_md_20ns.sh",
    ]
    resolved_gmx, gmx_source = resolve_gmx_binary(gmx)
    highfold = resolve_highfold2(None, None)
    membrane_templates = {
        key: {
            "label": config["label"],
            "found": Path(config["path"]).exists(),
            "path": str(config["path"]),
        }
        for key, config in MEMBRANE_TEMPLATES.items()
    }
    script_status = {name: (SCRIPTS / name).exists() for name in required_scripts}
    script_status.update(
        {
            f"dppg/{name}": (DPPG_SCRIPTS / name).exists()
            for name in (
                "auto_build_md.py",
                "auto_build_linear_md.py",
                "auto_build_headtail_md.py",
                "ions.mdp",
                "run_md_dppg_200ns.sh",
            )
        }
    )
    return {
        "scripts": script_status,
        "membrane_template": all(item["found"] for item in membrane_templates.values()),
        "membrane_templates": membrane_templates,
        "forcefield": FORCEFIELD.exists(),
        "specbond": SPECBOND.exists(),
        "gromacs_binary": resolved_gmx,
        "gromacs_source": gmx_source,
        "gromacs_found": gmx_source is not None,
        "bundled_gromacs_path": str(BUNDLED_GROMACS),
        "template_path": str(MEMBRANE_TEMPLATES[DEFAULT_MEMBRANE_TEMPLATE]["path"]),
        "forcefield_path": str(FORCEFIELD),
        "highfold2": {
            "found": highfold["found"],
            "dir": str(highfold["dir"]),
            "python": str(highfold["python"]),
            "prediction": str(highfold["prediction"]),
        },
        "slurm": {
            "enabled": ALLOW_SLURM,
            "found": shutil.which("sbatch") is not None,
            "sbatch": shutil.which("sbatch"),
            "squeue": shutil.which("squeue"),
        },
    }


def ensure_resources(gmx: str | None = None, membrane_template: str = DEFAULT_MEMBRANE_TEMPLATE) -> str:
    status = resource_status(gmx)
    missing = []
    missing.extend(name for name, exists in status["scripts"].items() if not exists)
    for key in ("forcefield", "specbond"):
        if not status[key]:
            missing.append(key)
    if membrane_template not in MEMBRANE_TEMPLATES:
        raise ValueError(f"Unknown membrane template: {membrane_template}")
    if not status["membrane_templates"][membrane_template]["found"]:
        missing.append(f"membrane_template:{membrane_template}")
    if missing:
        raise FileNotFoundError("Missing bundled resources: " + ", ".join(missing))
    if not status["gromacs_found"]:
        raise FileNotFoundError(
            "Cannot find GROMACS. Put a GROMACS installation under "
            f"{BUNDLED_GROMACS}, start the server with GMX=/path/to/gmx_mpi, "
            "or make gmx/gmx_mpi available in the server PATH."
        )
    return str(status["gromacs_binary"])


def split_header_params(value: str) -> dict[str, str]:
    params: dict[str, str] = {}
    for part in value.split(";"):
        if "=" not in part:
            continue
        key, raw = part.strip().split("=", 1)
        params[key.lower()] = raw.strip().strip('"')
    return params


def parse_multipart(headers, rfile) -> tuple[dict[str, str], dict[str, tuple[str, bytes]]]:
    content_type = headers.get("Content-Type", "")
    match = re.search(r"boundary=(?P<boundary>[^;]+)", content_type)
    if not match:
        raise ValueError("Expected multipart/form-data boundary.")
    boundary = match.group("boundary").strip('"').encode()
    length = int(headers.get("Content-Length", "0"))
    if not 0 < length <= MAX_UPLOAD:
        raise ValueError("Upload must be between 1 byte and 16 MiB in total.")
    body = rfile.read(length)
    if len(body) != length:
        raise ValueError("Incomplete upload.")
    fields: dict[str, str] = {}
    files: dict[str, tuple[str, bytes]] = {}

    for part in body.split(b"--" + boundary):
        part = part.strip(b"\r\n")
        if not part or part == b"--":
            continue
        if part.endswith(b"--"):
            part = part[:-2].rstrip(b"\r\n")
        if b"\r\n\r\n" not in part:
            continue
        raw_headers, data = part.split(b"\r\n\r\n", 1)
        disposition = ""
        for line in raw_headers.decode("utf-8", "replace").split("\r\n"):
            if line.lower().startswith("content-disposition:"):
                disposition = line.split(":", 1)[1].strip()
                break
        params = split_header_params(disposition)
        name = params.get("name")
        if not name:
            continue
        filename = params.get("filename")
        if filename:
            files[name] = (sanitize_name(filename, "upload") + ".pdb", data)
        else:
            fields[name] = data.decode("utf-8", "replace").strip()
    return fields, files


def replace_mdp_value(text: str, key: str, value: str) -> str:
    pattern = re.compile(rf"(?m)^(\s*{re.escape(key)}\s*=\s*).*$")
    if pattern.search(text):
        return pattern.sub(rf"\g<1>{value}", text)
    return text.rstrip() + f"\n{key:<24}= {value}\n"


def parse_mdp_float(text: str, key: str, default: float) -> float:
    match = re.search(rf"(?m)^\s*{re.escape(key)}\s*=\s*([0-9.eE+-]+)", text)
    return float(match.group(1)) if match else default


def write_duration_files(
    system_dir: Path,
    duration_ns: int,
    gmx: str,
    membrane_template: str,
) -> dict:
    if not (system_dir / "run_md_20ns.sh").exists():
        shutil.copy2(SCRIPTS / "run_md_20ns.sh", system_dir / "run_md_20ns.sh")
        (system_dir / "run_md_20ns.sh").chmod(0o755)
    base_mdp = system_dir / "step7_production.mdp"
    mdp_text = base_mdp.read_text()
    dt_ps = parse_mdp_float(mdp_text, "dt", 0.002)
    nsteps = int(round(duration_ns * 1000.0 / dt_ps))
    production_name = f"step7_production_{duration_ns}ns"
    generated_mdp = system_dir / f"{production_name}.mdp"
    generated_mdp.write_text(
        replace_mdp_value(mdp_text, "nsteps", str(nsteps))
        + f"\n; generated_by = auto_md_web\n; requested_duration_ns = {duration_ns}\n"
    )

    run_script = system_dir / f"run_md_generated_{duration_ns}ns.sh"
    if membrane_template == "dppg":
        run_script.write_text(
            f"""#!/usr/bin/env bash
set -Eeuo pipefail

GMX="${{GMX:-{gmx}}}"
THREADS="${{THREADS:-2}}"
PROD_NS="{duration_ns}"
export GMX THREADS PROD_NS
exec bash run_md_dppg_200ns.sh
"""
        )
        run_script.chmod(0o755)
        readme = system_dir / "README_RUN_GENERATED.md"
        readme.write_text(
            f"""# Generated DPPG GROMACS run files

Requested production duration: {duration_ns} ns

This directory uses the resumable DPPG workflow. Under Slurm, do not set a
physical GPU ID; GROMACS uses the GPU allocated through CUDA_VISIBLE_DEVICES.

```bash
GMX={gmx} THREADS=2 bash {run_script.name}
```
"""
        )
        return {
            "production_mdp": str(generated_mdp),
            "run_script": str(run_script),
            "segmented_run_script": None,
            "nsteps": nsteps,
            "dt_ps": dt_ps,
        }

    run_script.write_text(
        f"""#!/usr/bin/env bash
set -euo pipefail

GMX="${{GMX:-{gmx}}}"
GPU_ID="${{GPU_ID:-}}"
THREADS="${{THREADS:-2}}"

run_cpu_md() {{
    local step="$1"
    "$GMX" mdrun -v -deffnm "$step" -nb cpu -bonded cpu -pme cpu -ntomp "$THREADS"
}}

run_gpu_md() {{
    local step="$1"
    local args=(-v -deffnm "$step" -nb gpu -bonded gpu -pme gpu -update gpu -ntomp "$THREADS")
    if [[ -n "$GPU_ID" ]]; then
        args+=(-gpu_id "$GPU_ID")
    fi
    "$GMX" mdrun "${{args[@]}}"
}}

if [[ ! -f step6.0_minimization.gro ]]; then
    "$GMX" grompp -f step6.0_minimization.mdp -c system_ions.gro -r system_ions.gro -p topol.top -n index.ndx -o step6.0_minimization.tpr -maxwarn 1
    run_cpu_md step6.0_minimization
fi

for stage in 1 2 3 4 5 6; do
    current="step6.${{stage}}_equilibration"
    if [[ -f "${{current}}.gro" && -f "${{current}}.cpt" ]]; then
        echo "  ${{current}} already complete"
        continue
    fi
    if [[ "$stage" -eq 1 ]]; then
        previous="step6.0_minimization"
    else
        previous="step6.$((stage - 1))_equilibration"
    fi
    "$GMX" grompp -f "${{current}}.mdp" -c "${{previous}}.gro" -t "${{previous}}.cpt" -r system_ions.gro -p topol.top -n index.ndx -o "${{current}}.tpr"
    run_gpu_md "$current"
done

prod="{production_name}"
if [[ ! -f "${{prod}}.gro" || ! -f "${{prod}}.cpt" ]]; then
    "$GMX" grompp -f "{production_name}.mdp" -c step6.6_equilibration.gro -t step6.6_equilibration.cpt -p topol.top -n index.ndx -o "${{prod}}.tpr"
    run_gpu_md "$prod"
fi

echo "{duration_ns} ns production workflow complete: $prod"
"""
    )
    run_script.chmod(0o755)

    segmented = system_dir / f"run_md_segmented_{duration_ns}ns.sh"
    segmented.write_text(
        f"""#!/usr/bin/env bash
set -euo pipefail

GMX="${{GMX:-{gmx}}}"
GPU_ID="${{GPU_ID:-0}}"
THREADS="${{THREADS:-2}}"
PROD_SEGMENTS="{duration_ns}" bash run_md_20ns.sh
"""
    )
    segmented.chmod(0o755)

    readme = system_dir / "README_RUN_GENERATED.md"
    readme.write_text(
        f"""# Generated GROMACS run files

Requested production duration: {duration_ns} ns

One-shot production:

```bash
GMX={gmx} GPU_ID=0 THREADS=2 bash {run_script.name}
```

Segmented 1 ns production:

```bash
GMX={gmx} GPU_ID=0 THREADS=2 bash {segmented.name}
```

The one-shot script uses `{generated_mdp.name}`. The segmented script reuses
`step7_production.mdp` and runs {duration_ns} one-nanosecond segments, which is
usually easier to resume on a shared GPU server.
"""
    )
    return {
        "production_mdp": str(generated_mdp),
        "run_script": str(run_script),
        "segmented_run_script": str(segmented),
        "nsteps": nsteps,
        "dt_ps": dt_ps,
    }


def format_slurm_time(hours: int) -> str:
    days, remaining_hours = divmod(hours, 24)
    if days:
        return f"{days}-{remaining_hours:02d}:00:00"
    return f"{remaining_hours:02d}:00:00"


def submit_pair_md_slurm(
    job_dir: Path,
    linear_out: Path,
    cyclic_out: Path,
    duration_ns: int,
    gmx: str,
    cpus_per_task: int,
    memory_gb: int,
    time_hours: int,
    job_name: str,
) -> dict:
    sbatch = shutil.which("sbatch")
    if not sbatch:
        raise FileNotFoundError(
            "Slurm sbatch was not found. The systems were built, but MD was not submitted. "
            "Run the web server on the Slurm login node or leave automatic MD unchecked."
        )

    script_path = job_dir / f"submit_pair_md_{duration_ns}ns.sbatch"
    linear_log = job_dir / "linear_md_slurm.log"
    cyclic_log = job_dir / "cyclic_md_slurm.log"
    status_file = job_dir / "md_pair_status.txt"
    slurm_out = job_dir / "slurm-%j.out"
    slurm_err = job_dir / "slurm-%j.err"
    threads_per_run = max(1, cpus_per_task // 2)
    slurm_time = format_slurm_time(time_hours)
    slurm_job_name = sanitize_name(f"pmd_{job_name}", "peptide_md")[:64]

    script_path.write_text(
        f"""#!/usr/bin/env bash
""" + f"""#SBATCH --job-name={slurm_job_name}
#SBATCH --cpus-per-task={cpus_per_task}
#SBATCH --gres=gpu:1
#SBATCH --mem={memory_gb}G
#SBATCH --time={slurm_time}
#SBATCH --output={slurm_out}
#SBATCH --error={slurm_err}

set -uo pipefail
unset DISPLAY XAUTHORITY || true

GMX="${{GMX:-}}"
if [[ -z "$GMX" ]]; then
    GMX={shlex.quote(gmx)}
fi
THREADS="${{THREADS:-{threads_per_run}}}"
DURATION_NS="{duration_ns}"
export OMP_NUM_THREADS="$THREADS"

LINEAR_DIR={shlex.quote(str(linear_out))}
CYCLIC_DIR={shlex.quote(str(cyclic_out))}
STATUS_FILE={shlex.quote(str(status_file))}
LINEAR_LOG={shlex.quote(str(linear_log))}
CYCLIC_LOG={shlex.quote(str(cyclic_log))}

timestamp() {{
    date '+%Y-%m-%dT%H:%M:%S%z'
}}

echo "started_at=$(timestamp)" > "$STATUS_FILE"
echo "slurm_job_id=${{SLURM_JOB_ID:-unknown}}" >> "$STATUS_FILE"
echo "duration_ns=$DURATION_NS" >> "$STATUS_FILE"
echo "threads=$THREADS" >> "$STATUS_FILE"
echo "cuda_visible_devices=${{CUDA_VISIBLE_DEVICES:-slurm_managed}}" >> "$STATUS_FILE"

(
    set -e
    cd "$LINEAR_DIR"
    echo "[$(timestamp)] linear MD start"
    GMX="$GMX" GPU_ID="" THREADS="$THREADS" bash "run_md_generated_${{DURATION_NS}}ns.sh"
    echo "[$(timestamp)] linear MD done"
) > "$LINEAR_LOG" 2>&1 &
linear_pid=$!

(
    set -e
    cd "$CYCLIC_DIR"
    echo "[$(timestamp)] cyclic MD start"
    GMX="$GMX" GPU_ID="" THREADS="$THREADS" bash "run_md_generated_${{DURATION_NS}}ns.sh"
    echo "[$(timestamp)] cyclic MD done"
) > "$CYCLIC_LOG" 2>&1 &
cyclic_pid=$!

echo "linear_pid=$linear_pid" >> "$STATUS_FILE"
echo "cyclic_pid=$cyclic_pid" >> "$STATUS_FILE"

wait "$linear_pid"
linear_status=$?
wait "$cyclic_pid"
cyclic_status=$?

echo "finished_at=$(timestamp)" >> "$STATUS_FILE"
echo "linear_status=$linear_status" >> "$STATUS_FILE"
echo "cyclic_status=$cyclic_status" >> "$STATUS_FILE"

if [[ "$linear_status" -ne 0 || "$cyclic_status" -ne 0 ]]; then
    exit 1
fi
"""
    )
    script_path.chmod(0o755)
    result = subprocess.run(
        [sbatch, "--parsable", str(script_path)],
        cwd=job_dir,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if result.returncode:
        raise RuntimeError(f"sbatch failed: {result.stderr.strip() or result.stdout.strip()}")
    slurm_job_id = result.stdout.strip().split(";", 1)[0]
    submission = {
        "submitted": True,
        "scheduler": "slurm",
        "slurm_job_id": slurm_job_id,
        "script": str(script_path),
        "status_file": str(status_file),
        "linear_log": str(linear_log),
        "cyclic_log": str(cyclic_log),
        "slurm_output_pattern": str(slurm_out),
        "slurm_error_pattern": str(slurm_err),
        "cpus_per_task": cpus_per_task,
        "threads_per_run": threads_per_run,
        "memory_gb": memory_gb,
        "time_limit": slurm_time,
        "gpus": 1,
        "duration_ns": duration_ns,
        "queue_command": f"squeue -j {slurm_job_id}",
        "cancel_command": f"scancel {slurm_job_id}",
    }
    (job_dir / "slurm_submission.json").write_text(
        json.dumps(submission, ensure_ascii=False, indent=2) + "\n"
    )
    return {
        **submission,
        "started": True,
    }


def run_command(
    command: list[str],
    cwd: Path,
    log_path: Path,
    env: dict | None = None,
    timeout: int | None = None,
) -> None:
    with log_path.open("w") as log:
        log.write("+ " + " ".join(command) + "\n\n")
        log.flush()
        result = subprocess.run(
            command,
            cwd=cwd,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout,
        )
    if result.returncode:
        raise RuntimeError(
            f"Command failed with exit code {result.returncode}. See {log_path}"
        )


def sequence_from_pdb(path: Path) -> str:
    residues: list[tuple[str, int, str, str]] = []
    seen = set()
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith("ATOM  "):
            continue
        chain = line[21:22].strip() or "A"
        residue_number_text = line[22:26].strip()
        insertion = line[26:27].strip()
        residue_name = line[17:20].strip().upper()
        if residue_name not in AA3_TO_1:
            continue
        try:
            residue_number = int(residue_number_text)
        except ValueError:
            continue
        key = (chain, residue_number, insertion, residue_name)
        if key in seen:
            continue
        seen.add(key)
        residues.append(key)
    if not residues:
        raise ValueError(f"No standard amino-acid residues found in {path.name}.")

    chains: dict[str, list[tuple[str, int, str, str]]] = {}
    for residue in residues:
        chains.setdefault(residue[0], []).append(residue)
    selected_chain, selected_residues = max(chains.items(), key=lambda item: len(item[1]))
    selected_residues.sort(key=lambda item: (item[1], item[2]))
    sequence = "".join(AA3_TO_1[item[3]] for item in selected_residues)
    if len(sequence) < 2:
        raise ValueError(f"Parsed peptide sequence is too short from chain {selected_chain}.")
    return sequence


def write_fasta(path: Path, name: str, sequence: str) -> None:
    lines = [f">{sanitize_name(name, 'peptide')}"]
    for start in range(0, len(sequence), 80):
        lines.append(sequence[start : start + 80])
    path.write_text("\n".join(lines) + "\n")


def highfold_pdb_state(path: Path) -> str:
    name = path.name.lower()
    if re.search(r"(^|[_\-.])unrelaxed([_\-.]|$)", name):
        return "unrelaxed"
    if re.search(r"(^|[_\-.])relaxed([_\-.]|$)", name):
        return "relaxed"
    return "unknown"


def highfold_pdb_rank(path: Path) -> int:
    match = re.search(r"rank[_-]?(\d+)", path.name.lower())
    return int(match.group(1)) if match else 9999


def select_highfold_pdb(result_dir: Path, prefer_relaxed: bool) -> Path:
    pdbs = [path for path in result_dir.rglob("*.pdb") if path.is_file()]
    if not pdbs:
        raise FileNotFoundError(f"HighFold2 did not produce a PDB under {result_dir}.")

    state_priority = (
        {"relaxed": 3, "unknown": 2, "unrelaxed": 1}
        if prefer_relaxed
        else {"unrelaxed": 3, "unknown": 2, "relaxed": 1}
    )

    def score(path: Path) -> tuple[int, int, float, str]:
        state = highfold_pdb_state(path)
        rank = highfold_pdb_rank(path)
        return (state_priority[state], -rank, path.stat().st_mtime, path.name)

    return max(pdbs, key=score)


def run_highfold2_prediction(
    linear_pdb: Path,
    cyclization: str,
    job_name: str,
    job_dir: Path,
    fields: dict[str, str],
) -> dict:
    highfold = resolve_highfold2(None, None)
    if not highfold["found"]:
        raise FileNotFoundError(
            "HighFold2 is not configured. Set HIGHFOLD2_DIR/HIGHFOLD2_PYTHON "
            "on the server."
        )

    linear_sequence = sequence_from_pdb(linear_pdb)
    if cyclization == "disulfide":
        cyclic_sequence = f"C{linear_sequence}C"
    else:
        cyclic_sequence = linear_sequence

    highfold_dir = job_dir / "highfold2"
    highfold_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = highfold_dir / f"{sanitize_name(job_name)}_{cyclization}.fasta"
    write_fasta(fasta_path, job_name, cyclic_sequence)
    result_dir = highfold_dir / f"{sanitize_name(job_name)}_{cyclization}_result"

    recycle = parse_int(fields.get("highfold_num_recycle"), 6, 1, 48)
    relax = parse_int(fields.get("highfold_num_relax"), 0, 0, 5)
    timeout_minutes = parse_int(fields.get("highfold_timeout_minutes"), 720, 5, 720 if LINK_ORIGIN else 10080)
    model_type = fields.get("highfold_model_type") or "alphafold2_multimer_v3"
    msa_mode = fields.get("highfold_msa_mode") or "single_sequence"

    command = [
        str(highfold["python"]),
        str(highfold["prediction"]),
        "--model-type",
        model_type,
        "--msa-mode",
        msa_mode,
        str(fasta_path),
        str(result_dir),
        "--flag-cyclic-peptide",
        "1",
        "--flag-nc",
        "1" if cyclization == "headtail" else "0",
        "--num-recycle",
        str(recycle),
        "--num-relax",
        str(relax),
        "--overwrite-existing-results",
    ]
    if cyclization == "disulfide":
        command.extend(["--index-ss", "0", "0", str(len(cyclic_sequence) - 1)])
    if relax > 0:
        command.append("--amber")

    env = activated_highfold_env(highfold["python"])
    env["CUDA_VISIBLE_DEVICES"] = ""
    env.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")
    run_command(
        command,
        cwd=highfold["dir"],
        log_path=job_dir / "highfold2_prediction.log",
        env=env,
        timeout=timeout_minutes * 60,
    )

    prefer_relaxed = relax > 0
    generated_pdb = select_highfold_pdb(result_dir, prefer_relaxed=prefer_relaxed)
    selected_state = highfold_pdb_state(generated_pdb)
    copied_pdb = highfold_dir / f"{sanitize_name(job_name)}_{cyclization}_highfold2.pdb"
    shutil.copy2(generated_pdb, copied_pdb)
    return {
        "linear_sequence": linear_sequence,
        "cyclic_sequence": cyclic_sequence,
        "fasta": str(fasta_path),
        "result_dir": str(result_dir),
        "selected_pdb": str(generated_pdb),
        "selected_pdb_state": selected_state,
        "preferred_pdb_state": "relaxed" if prefer_relaxed else "unrelaxed",
        "copied_pdb": str(copied_pdb),
        "command": " ".join(command),
        "cpu_only": True,
        "activated_env": str(highfold["python"].parent.parent),
        "num_recycle": recycle,
        "num_relax": relax,
        "model_type": model_type,
        "msa_mode": msa_mode,
    }


def builder_command(
    script: Path,
    template: Path,
    membrane_template: str,
    peptide: Path,
    output: Path,
    gmx: str,
    z_offset: float,
    placement_mode: str,
    lowest_atom_surface_distance: float,
    orientation_mode: str,
    rotation_x: float | None,
    rotation_y: float | None,
    rotation_z: float,
    skip_genion: bool,
    specbond: bool,
) -> list[str]:
    if membrane_template == "dppg":
        placement_map = {
            "com_z_offset": "com_offset",
            "lowest_atom_to_upper_surface": "lowest_atom_to_upper_p",
        }
        orientation_map = {
            "original": "principal_plane_parallel",
            "auto": "auto_min_z_span",
            "parallel_surface": "principal_plane_parallel",
            "manual": "principal_plane_parallel",
        }
        command = [
            sys.executable,
            str(script),
            "--template",
            str(template),
            "--mdp-source",
            str(template),
            "--peptide",
            str(peptide),
            "--output",
            str(output),
            "--gmx",
            gmx,
            "--forcefield",
            "charmm36-jul2022",
            "--forcefield-dir",
            str(FORCEFIELD),
            "--peptide-posres-profile",
            "default",
            "--z-offset",
            f"{z_offset:.3f}",
            "--placement-mode",
            placement_map[placement_mode],
            "--lowest-atom-surface-distance",
            f"{lowest_atom_surface_distance:.3f}",
            "--orientation-mode",
            orientation_map[orientation_mode],
            "--rotation-z",
            f"{rotation_z:.3f}",
            "--charge-face-to-membrane",
        ]
        if orientation_mode in {"original", "manual"}:
            command.extend([
                "--rotation-x",
                f"{(rotation_x or 0.0):.3f}",
                "--rotation-y",
                f"{(rotation_y or 0.0):.3f}",
            ])
        if script.name == "auto_build_linear_md.py":
            command.extend(["--unmarked-c-terminus", "charged_carboxylate"])
        if skip_genion:
            command.append("--skip-genion")
        return command

    command = [
        sys.executable,
        str(script),
        "--template",
        str(template),
        "--peptide",
        str(peptide),
        "--output",
        str(output),
        "--gmx",
        gmx,
        "--forcefield",
        "charmm36-jul2022",
        "--forcefield-dir",
        str(FORCEFIELD),
        "--z-offset",
        f"{z_offset:.3f}",
        "--placement-mode",
        placement_mode,
        "--lowest-atom-surface-distance",
        f"{lowest_atom_surface_distance:.3f}",
        "--rotation-z",
        f"{rotation_z:.3f}",
    ]
    if script.name == "auto_build_md.py":
        command.extend(["--orientation-mode", orientation_mode])
        if rotation_x is not None:
            command.extend(["--rotation-x", f"{rotation_x:.3f}"])
        if rotation_y is not None:
            command.extend(["--rotation-y", f"{rotation_y:.3f}"])
    else:
        if orientation_mode == "original":
            command.extend(["--rotation-x", "0.000", "--rotation-y", "0.000"])
        elif orientation_mode == "manual":
            command.extend([
                "--rotation-x",
                f"{(rotation_x or 0.0):.3f}",
                "--rotation-y",
                f"{(rotation_y or 0.0):.3f}",
            ])
    if specbond:
        command.extend(["--specbond-file", str(SPECBOND)])
    if skip_genion:
        command.append("--skip-genion")
    return command


def make_zip(job_dir: Path, job_id: str, downloads: Path) -> Path:
    downloads.mkdir(parents=True, exist_ok=True)
    archive_base = downloads / job_id
    archive_path = shutil.make_archive(str(archive_base), "zip", root_dir=job_dir)
    return Path(archive_path)


def make_download_copy(source: Path, job_id: str, label: str, suffix: str, downloads: Path) -> Path:
    downloads.mkdir(parents=True, exist_ok=True)
    extension = suffix or source.suffix
    if not extension.startswith("."):
        extension = f".{extension}"
    preview_path = downloads / f"{sanitize_name(job_id)}_{sanitize_name(label)}{extension.lower()}"
    shutil.copy2(source, preview_path)
    return preview_path


def pdb_element(atom_name: str, res_name: str) -> str:
    atom = re.sub(r"[^A-Za-z]", "", atom_name).upper()
    res = res_name.upper()
    if res == "POT":
        return "K"
    if res == "CLA" or atom.startswith("CL"):
        return "CL"
    if atom.startswith("NA"):
        return "NA"
    if atom.startswith("MG"):
        return "MG"
    if atom.startswith("ZN"):
        return "ZN"
    if atom.startswith("CA") and res not in AA_RESNAMES:
        return "CA"
    if atom.startswith("SM"):
        return "S"
    return (atom[:1] or "C").upper()


def gro_to_ngl_preview_pdb(source: Path, target: Path, max_atoms: int = 120_000) -> dict:
    """Create a smaller non-water PDB preview for browser visualization only."""
    kept = 0
    skipped_water = 0
    skipped_limit = 0
    lines = source.read_text(errors="replace").splitlines()
    atom_lines = lines[2:-1] if len(lines) > 3 else []
    output = [
        f"REMARK NGL preview converted from {source.name}",
        "REMARK Water molecules are omitted from this visualization preview.",
    ]

    for raw in atom_lines:
        if len(raw) < 44:
            continue
        res_name_raw = raw[5:10].strip().upper()
        if res_name_raw in WATER_RESNAMES:
            skipped_water += 1
            continue
        if kept >= max_atoms:
            skipped_limit += 1
            continue
        atom_name = raw[10:15].strip() or "X"
        try:
            res_id = int(raw[0:5])
            x = float(raw[20:28]) * 10.0
            y = float(raw[28:36]) * 10.0
            z = float(raw[36:44]) * 10.0
        except ValueError:
            continue

        kept += 1
        serial = kept % 100000 or 99999
        res_id_pdb = res_id % 10000 or 9999
        if res_name_raw in {"CYS2", "CYX"}:
            res_name = "CYS"
        else:
            res_name = res_name_raw[:3]
        record = "ATOM" if res_name_raw in AA_RESNAMES else "HETATM"
        element = pdb_element(atom_name, res_name_raw)
        output.append(
            f"{record:<6}{serial:5d} {atom_name[:4]:>4s} {res_name:>3s} A{res_id_pdb:4d}"
            f"    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}"
        )

    output.append("END")
    target.write_text("\n".join(output) + "\n")
    return {
        "format": "pdb",
        "water_atoms_omitted": skipped_water,
        "atoms_in_preview": kept,
        "atoms_skipped_by_limit": skipped_limit,
    }


def make_system_preview(source: Path, job_id: str, label: str, downloads: Path) -> dict:
    downloads.mkdir(parents=True, exist_ok=True)
    preview_pdb = downloads / f"{sanitize_name(job_id)}_{sanitize_name(label)}_ngl_preview.pdb"
    preview_meta = gro_to_ngl_preview_pdb(source, preview_pdb)
    source_gro = make_download_copy(source, job_id, f"{label}_source", ".gro", downloads)
    entry = download_entry(preview_pdb, f"{label} NGL preview")
    entry.update(preview_meta)
    entry["source_gro_url"] = f"/downloads/{source_gro.name}"
    entry["source_gro_file_name"] = source_gro.name
    return entry


def download_entry(path: Path, label: str) -> dict:
    return {
        "label": label,
        "file_name": path.name,
        "url": f"/downloads/{path.name}",
        "size_bytes": path.stat().st_size,
    }


def read_preview_pdb_text(path: Path, max_bytes: int = 5_000_000) -> str | None:
    if path.stat().st_size > max_bytes:
        return None
    return path.read_text(errors="replace")


class Handler(BaseHTTPRequestHandler):
    server_version = "PeptideMDWeb/1.0"
    timeout = 60

    def downloads_dir(self):
        if not LINK_ORIGIN:
            return DOWNLOADS
        key = link_access.session_key(self.headers.get("Cookie"))
        return DOWNLOADS / key if key else None

    def authorized(self) -> bool:
        if LINK_ORIGIN:
            if self.headers.get("Host", "").lower() == urlsplit(LINK_ORIGIN).netloc:
                return True
            self.send_error(403, "Use the published website URL")
            return False
        supplied = self.headers.get("Authorization", "").encode("utf-8")
        if hmac.compare_digest(supplied, self.server.expected_auth):
            return True
        self.send_response(401)
        self.send_header("WWW-Authenticate", 'Basic realm="Peptide MD Builder"')
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", "0")
        self.end_headers()
        return False

    def log_message(self, fmt: str, *args) -> None:
        print(f"[{self.log_date_time_string()}] {fmt % args}")

    def send_json(self, payload: dict, status: int = 200) -> None:
        data = json.dumps(payload, ensure_ascii=False, indent=2).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def send_file(self, path: Path, content_type: str, cookie: str | None = None) -> None:
        if not path.exists() or not path.is_file():
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        if cookie:
            self.send_header("Set-Cookie", cookie)
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Content-Length", str(path.stat().st_size))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        with path.open("rb") as source:
            shutil.copyfileobj(source, self.wfile)

    def do_GET(self) -> None:
        if not self.authorized():
            return
        path = unquote(self.path.split("?", 1)[0])
        if path == "/api/resources":
            gmx = os.environ.get("GMX", "")
            status = resource_status(gmx)
            if LINK_ORIGIN:
                status = {
                    **{k: status[k] for k in ("scripts", "gromacs_found", "gromacs_source", "forcefield", "specbond")},
                    "membrane_templates": {k: {"found": v["found"]} for k, v in status["membrane_templates"].items()},
                    "highfold2": {"found": status["highfold2"]["found"]},
                    "slurm": {"enabled": False, "found": False},
                    "link_access": True,
                }
            self.send_json(status)
            return
        if path.startswith("/downloads/"):
            raw_name = Path(path.rsplit("/", 1)[-1]).name
            suffix = Path(raw_name).suffix.lower()
            if suffix not in {".zip", ".pdb", ".gro"}:
                self.send_error(404)
                return
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", raw_name):
                self.send_error(404)
                return
            filename = raw_name
            directory = self.downloads_dir()
            if directory is None:
                self.send_error(404)
                return
            download_path = directory / filename
            content_types = {
                ".zip": "application/zip",
                ".pdb": "chemical/x-pdb; charset=utf-8",
                ".gro": "chemical/x-gromos87; charset=utf-8",
            }
            content_type = content_types[suffix]
            self.send_file(download_path, content_type)
            return
        if path in {"/", "/index.html"}:
            cookie = None
            if LINK_ORIGIN and self.downloads_dir() is None:
                cookie = link_access.new_cookie(LINK_ORIGIN.startswith("https://"))
            self.send_file(APP_DIR / "index.html", "text/html; charset=utf-8", cookie)
            return
        if path == "/styles.css":
            self.send_file(APP_DIR / "styles.css", "text/css; charset=utf-8")
            return
        if path == "/app.js":
            self.send_file(APP_DIR / "app.js", "application/javascript; charset=utf-8")
            return
        if path in {"/vendor/3Dmol-min.js", "/vendor/ngl.js"}:
            vendor_file = APP_DIR / path.lstrip("/")
            content_type = "application/javascript; charset=utf-8" if vendor_file.suffix == ".js" else "text/plain; charset=utf-8"
            self.send_file(vendor_file, content_type)
            return
        self.send_error(404)

    def do_POST(self) -> None:
        if not self.authorized():
            return
        if self.path != "/api/build":
            self.send_error(404)
            return
        origin = self.headers.get("Origin")
        if LINK_ORIGIN and (origin != LINK_ORIGIN or self.downloads_dir() is None):
            self.send_json({"ok": False, "error": "请从本站首页进入，并允许浏览器保存 Cookie。"}, status=403)
            return
        if origin and origin not in {"http://" + self.headers.get("Host", ""), "https://" + self.headers.get("Host", "")}:
            self.send_error(403)
            return
        if not BUILD_SLOT.acquire(blocking=False):
            self.send_json({"ok": False, "error": "A build is already running."}, status=429)
            return
        try:
            fields, files = parse_multipart(self.headers, self.rfile)
            response = self.build_systems(fields, files)
            self.send_json(response)
        except ValueError as exc:
            self.send_json({"ok": False, "error": str(exc)}, status=400)
        except Exception as exc:  # noqa: BLE001 - user-facing web endpoint.
            if LINK_ORIGIN:
                self.log_message("Build failed: %s", exc)
            message = "构建失败；请联系管理员查看服务日志。" if LINK_ORIGIN else str(exc)
            self.send_json({"ok": False, "error": message}, status=500)
        finally:
            BUILD_SLOT.release()

    def build_systems(self, fields: dict[str, str], files: dict[str, tuple[str, bytes]]) -> dict:
        cyclic_source = fields.get("cyclic_source", "upload")
        if cyclic_source not in {"upload", "highfold2"}:
            raise ValueError("cyclic_source must be upload or highfold2.")
        if "linear_pdb" not in files:
            raise ValueError("Please upload linear_pdb.")
        if cyclic_source == "upload" and "cyclic_pdb" not in files:
            raise ValueError("Please upload cyclic_pdb or choose HighFold2 generation.")

        cyclization = fields.get("cyclization", "headtail")
        if cyclization not in {"headtail", "disulfide"}:
            raise ValueError("cyclization must be headtail or disulfide.")

        membrane_template = fields.get("membrane_template", DEFAULT_MEMBRANE_TEMPLATE)
        if membrane_template not in MEMBRANE_TEMPLATES:
            raise ValueError("Unknown membrane template.")
        membrane_config = MEMBRANE_TEMPLATES[membrane_template]
        template_path = Path(membrane_config["path"])
        if cyclization == "disulfide" and membrane_config["disulfide_script"] is None:
            raise ValueError(
                "The DPPG workflow currently supports linear and head-to-tail cyclic peptides only. "
                "Choose POPE:POPG 3:1 for disulfide cyclization."
            )

        if any(key in fields for key in ("gmx", "highfold_dir", "highfold_python", "output_root")):
            raise ValueError("Paths and executables are configured only on the server.")
        if parse_bool(fields.get("run_md_after_build")) and (LINK_ORIGIN or not ALLOW_SLURM):
            raise ValueError("Slurm submission has not been enabled by the operator.")
        if LINK_ORIGIN:
            if (fields.get("highfold_msa_mode", "single_sequence") != "single_sequence" or
                    fields.get("highfold_model_type", "alphafold2_multimer_v3") != "alphafold2_multimer_v3"):
                raise ValueError("访客模式仅开放本站默认的 HighFold2 模型和单序列输入。")
            for _, content in files.values():
                atoms = [line for line in content.splitlines() if line.startswith((b"ATOM  ", b"HETATM"))]
                if not 0 < len(atoms) <= 10000 or len({a[21:27] for a in atoms}) > 200:
                    raise ValueError("访客上传限单个肽 PDB，最多 200 个残基、10,000 条原子记录。")
            if shutil.disk_usage(STATE).free < 5 * 1024**3:
                raise ValueError("服务器剩余空间低于 5 GiB，请联系管理员。")
            since = time.time() - 86400
            if sum(p.stat().st_mtime >= since for p in DEFAULT_OUTPUT_ROOT.iterdir() if p.is_dir()) >= 20:
                raise ValueError("最近 24 小时的访客构建名额已用完，请稍后再试。")
        gmx_requested = os.environ.get("GMX", "")
        gmx = ensure_resources(gmx_requested, membrane_template)

        duration_ns = parse_int(fields.get("duration_ns"), 30, 1, 1000)
        run_md_after_build = parse_bool(fields.get("run_md_after_build"))
        slurm_cpus = parse_int(fields.get("slurm_cpus"), 8, 2, 128)
        slurm_memory_gb = parse_int(fields.get("slurm_memory_gb"), 16, 1, 1024)
        slurm_time_hours = parse_int(fields.get("slurm_time_hours"), 168, 1, 24 * 30)
        z_offset = parse_float(fields.get("z_offset"), 2.80)
        placement_mode = fields.get("placement_mode", "com_z_offset")
        if placement_mode not in {"com_z_offset", "lowest_atom_to_upper_surface"}:
            raise ValueError("placement_mode must be com_z_offset or lowest_atom_to_upper_surface.")
        lowest_atom_surface_distance = parse_float(
            fields.get("lowest_atom_surface_distance"), 1.0
        )
        orientation_mode = fields.get("orientation_mode", "parallel_surface")
        if orientation_mode not in {"original", "auto", "parallel_surface", "manual"}:
            raise ValueError("orientation_mode must be original, auto, parallel_surface, or manual.")
        rotation_x = parse_optional_float(fields.get("rotation_x"))
        rotation_y = parse_optional_float(fields.get("rotation_y"))
        rotation_z = parse_float(fields.get("rotation_z"), 0.0)
        skip_genion = parse_bool(fields.get("skip_genion"))
        job_name = sanitize_name(fields.get("job_name", "peptide_job"))
        job_id = f"{job_name[:32]}_{time.strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:24]}"
        output_root = DEFAULT_OUTPUT_ROOT
        downloads = self.downloads_dir()
        if downloads is None:
            raise ValueError("Open the site in a browser before building.")

        job_dir = output_root / job_id
        upload_dir = job_dir / "uploads"
        linear_out = job_dir / "linear"
        cyclic_out = job_dir / ("headtail" if cyclization == "headtail" else "disulfide")
        upload_dir.mkdir(parents=True)

        linear_name, linear_bytes = files["linear_pdb"]
        linear_pdb = upload_dir / ("linear_" + linear_name)
        linear_pdb.write_bytes(linear_bytes)

        highfold_summary = None
        if cyclic_source == "highfold2":
            highfold_summary = run_highfold2_prediction(
                linear_pdb,
                cyclization,
                job_name,
                job_dir,
                fields,
            )
            cyclic_pdb = Path(highfold_summary["copied_pdb"])
            preview_pdb = make_download_copy(cyclic_pdb, job_id, "highfold2_cyclic", ".pdb", downloads)
            highfold_summary["preview_url"] = f"/downloads/{preview_pdb.name}"
            highfold_summary["preview_pdb_text"] = read_preview_pdb_text(preview_pdb)
        else:
            cyclic_name, cyclic_bytes = files["cyclic_pdb"]
            cyclic_pdb = upload_dir / ("cyclic_" + cyclic_name)
            cyclic_pdb.write_bytes(cyclic_bytes)

        linear_cmd = builder_command(
            Path(membrane_config["linear_script"]),
            template_path,
            membrane_template,
            linear_pdb,
            linear_out,
            gmx,
            z_offset,
            placement_mode,
            lowest_atom_surface_distance,
            orientation_mode,
            rotation_x,
            rotation_y,
            rotation_z,
            skip_genion,
            specbond=False,
        )
        cyclic_script = Path(
            membrane_config["headtail_script"]
            if cyclization == "headtail"
            else membrane_config["disulfide_script"]
        )
        cyclic_cmd = builder_command(
            cyclic_script,
            template_path,
            membrane_template,
            cyclic_pdb,
            cyclic_out,
            gmx,
            z_offset,
            placement_mode,
            lowest_atom_surface_distance,
            orientation_mode,
            rotation_x,
            rotation_y,
            rotation_z,
            skip_genion,
            specbond=cyclization == "disulfide",
        )

        run_command(linear_cmd, APP_DIR, job_dir / "build_linear.log")
        run_command(cyclic_cmd, APP_DIR, job_dir / "build_cyclic.log")

        generated = {
            "linear": write_duration_files(linear_out, duration_ns, gmx, membrane_template),
            "cyclic": write_duration_files(cyclic_out, duration_ns, gmx, membrane_template),
        }
        system_previews = {}
        linear_system = linear_out / "system_ions.gro"
        cyclic_system = cyclic_out / "system_ions.gro"
        if linear_system.exists():
            system_previews["linear"] = make_system_preview(linear_system, job_id, "linear_system_ions", downloads)
        if cyclic_system.exists():
            system_previews["cyclic"] = make_system_preview(cyclic_system, job_id, "cyclic_system_ions", downloads)
        md_run_summary = None
        if run_md_after_build:
            md_run_summary = submit_pair_md_slurm(
                job_dir=job_dir,
                linear_out=linear_out,
                cyclic_out=cyclic_out,
                duration_ns=duration_ns,
                gmx=gmx,
                cpus_per_task=slurm_cpus,
                memory_gb=slurm_memory_gb,
                time_hours=slurm_time_hours,
                job_name=job_name,
            )
        summary = {
            "ok": True,
            "job_id": job_id,
            "job_dir": str(job_dir),
            "cyclization": cyclization,
            "membrane_template": membrane_template,
            "membrane_label": membrane_config["label"],
            "duration_ns": duration_ns,
            "cyclic_source": cyclic_source,
            "placement": {
                "placement_mode": placement_mode,
                "lowest_atom_surface_distance_nm": lowest_atom_surface_distance,
                "orientation_mode": orientation_mode,
                "rotation_x_deg": rotation_x,
                "rotation_y_deg": rotation_y,
                "rotation_z_deg": rotation_z,
                "z_offset_nm": z_offset,
            },
            "highfold2": highfold_summary,
            "outputs": {
                "linear": str(linear_out),
                "cyclic": str(cyclic_out),
            },
            "generated": generated,
            "system_previews": system_previews,
            "md_run": md_run_summary,
            "logs": {
                "linear": str(job_dir / "build_linear.log"),
                "cyclic": str(job_dir / "build_cyclic.log"),
            },
            "run_hint": {
                "linear": f"cd {linear_out} && GMX={gmx} THREADS=2 bash run_md_generated_{duration_ns}ns.sh",
                "cyclic": f"cd {cyclic_out} && GMX={gmx} THREADS=2 bash run_md_generated_{duration_ns}ns.sh",
            },
        }
        expected_zip_path = downloads / f"{job_id}.zip"
        summary["download_url"] = f"/downloads/{expected_zip_path.name}"
        summary["zip_path"] = str(expected_zip_path)
        (job_dir / "build_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2)
        )
        zip_path = make_zip(job_dir, job_id, downloads)
        summary["download_url"] = f"/downloads/{zip_path.name}"
        summary["zip_path"] = str(zip_path)
        if LINK_ORIGIN:
            # Browsers need preview URLs and portable commands, not workstation paths.
            response = {k: summary[k] for k in ("ok", "job_id", "membrane_label", "cyclic_source",
                                                "system_previews", "download_url")}
            response["run_hint"] = {k: f"(cd {p.name} && bash run_md_generated_{duration_ns}ns.sh)"
                                    for k, p in (("linear", linear_out), ("cyclic", cyclic_out))}
            if highfold_summary:
                h = {k: highfold_summary[k] for k in ("preview_url", "preview_pdb_text", "selected_pdb_state", "preferred_pdb_state")}
                h["copied_pdb"] = str(Path(highfold_summary["copied_pdb"]).relative_to(job_dir))
                response["highfold2"] = h
            return response
        return summary


def main() -> None:
    port = int(os.environ.get("PEPTIDE_MD_PORT", "18765"))
    host = link_access.bind_host(LINK_ORIGIN, port)
    os.umask(0o077)
    expected_auth = None
    if not LINK_ORIGIN:
        if not PASSWORD_FILE.is_file() or PASSWORD_FILE.stat().st_mode & 0o077:
            raise SystemExit(f"Configure a private (0600) password file first: {PASSWORD_FILE}")
        password = PASSWORD_FILE.read_bytes().strip()
        if len(password) < 20:
            raise SystemExit("A random password of at least 20 characters is required.")
        expected_auth = b"Basic " + base64.b64encode(b"lab:" + password)
    for directory in (DOWNLOADS, DEFAULT_OUTPUT_ROOT):
        directory.mkdir(parents=True, exist_ok=True)
    httpd = ThreadingHTTPServer((host, port), Handler)
    httpd.expected_auth = expected_auth
    print(f"Peptide MD Builder running at http://{host}:{port}")
    for key, config in MEMBRANE_TEMPLATES.items():
        print(f"Bundled membrane template [{key}]: {config['path']}")
    print(f"Bundled force field: {FORCEFIELD}")
    httpd.serve_forever()


if __name__ == "__main__":
    main()

#!/usr/bin/env bash
set -euo pipefail
umask 077
app=$(cd "$(dirname "$0")/.." && pwd -P)
conf="${HOME}/.config/peptide-md-builder"
envfile="$conf/site.env"
unit=peptide-md-builder-lab.service
cd "$app"

configure() {
    mkdir -p "$conf"
    if [[ ! -e "$envfile" ]]; then
        local py="${PYTHON_BIN:-$(command -v python3)}"
        local resources="${PEPTIDE_MD_RESOURCES:-$app/bundled}"
        local state="${PEPTIDE_MD_STATE:-$HOME/.local/share/peptide-md-builder}"
        ( set -C
          printf 'PYTHON_BIN=%q\nPEPTIDE_MD_RESOURCES=%q\nPEPTIDE_MD_STATE=%q\n' "$py" "$resources" "$state"
          printf 'GMX=%q\nPEPTIDE_MD_PORT=%q\nPEPTIDE_MD_ALLOW_SLURM=%q\n' "${GMX:-gmx_mpi}" "${PEPTIDE_MD_PORT:-18765}" "${PEPTIDE_MD_ALLOW_SLURM:-0}"
          printf 'PATH=%q\n' "$PATH"
          if [[ -n "${HIGHFOLD2_DIR:-}" ]]; then printf 'HIGHFOLD2_DIR=%q\n' "$HIGHFOLD2_DIR"; fi
          if [[ -n "${HIGHFOLD2_PYTHON:-}" ]]; then printf 'HIGHFOLD2_PYTHON=%q\n' "$HIGHFOLD2_PYTHON"; fi
        ) > "$envfile"
    fi
    if [[ ! -e "$conf/password" ]]; then
        ( set -C; "${PYTHON_BIN:-python3}" -c 'import secrets; print(secrets.token_urlsafe(32))' > "$conf/password" )
    fi
    echo "Private config: $envfile; login: lab; password file: $conf/password"
}

load_config() {
    [[ -f "$envfile" ]] || { echo "Run 'bash deploy/workstation.sh configure' first." >&2; exit 1; }
    set -a
    source "$envfile"
    if [[ -f "$conf/link.env" ]]; then source "$conf/link.env"; fi
    PEPTIDE_MD_PASSWORD_FILE="$conf/password"
    set +a
}

check() {
    "$PYTHON_BIN" - <<'PY'
import os, subprocess, sys
from pathlib import Path
if sys.version_info < (3, 10):
    sys.exit("Python >= 3.10 required")
import server as s
status = s.resource_status()
checks = dict(status["scripts"])
checks["GROMACS"] = status["gromacs_found"]
if checks["GROMACS"]:
    checks["GROMACS"] = subprocess.run([status["gromacs_binary"], "--version"], stdout=subprocess.DEVNULL).returncode == 0
checks["CHARMM36"] = (s.FORCEFIELD / "forcefield.itp").is_file()
checks["specbond"] = s.SPECBOND.is_file()
if not s.LINK_ORIGIN:
    checks["private password"] = (s.PASSWORD_FILE.is_file() and not s.PASSWORD_FILE.stat().st_mode & 0o077
                                  and len(s.PASSWORD_FILE.read_bytes().strip()) >= 20)
for key, config in s.MEMBRANE_TEMPLATES.items():
    template = config["path"]
    lipids = ["DPPG"] if key == "dppg" else ["POPE", "POPG"]
    names = ["step5_input.gro", "topol.top", "step6.0_minimization.mdp", "step7_production.mdp",
             *[f"step6.{i}_equilibration.mdp" for i in range(1, 7)],
             *[f"toppar/{lipid}.itp" for lipid in lipids]]
    checks[config["label"]] = all((template / name).is_file() for name in names)
if s.ALLOW_SLURM:
    checks["Slurm (enabled)"] = status["slurm"]["found"]
print("Optional HighFold2:", "available" if status["highfold2"]["found"] else "not configured")
for name, ok in checks.items():
    print(("OK    " if ok else "FAIL  ") + name)
if not all(checks.values()):
    sys.exit("Fix failed checks in your private site.env. No job submitted.")
PY
}

probe() {
    "$PYTHON_BIN" - <<'PY'
import base64, json, os, sys
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import ProxyHandler, Request, build_opener
from link_access import bind_host
origin = os.environ.get("PEPTIDE_MD_LINK_URL", "")
port = int(os.environ["PEPTIDE_MD_PORT"])
url = f"http://{bind_host(origin, port)}:{port}/api/resources"
if origin:
    headers = {"Host": urlsplit(origin).netloc}
else:
    auth = base64.b64encode(b"lab:" + Path(os.environ["PEPTIDE_MD_PASSWORD_FILE"]).read_bytes().strip()).decode()
    headers = {"Authorization": "Basic " + auth}
with build_opener(ProxyHandler({})).open(Request(url, headers=headers), timeout=3) as response:
    d = json.load(response)
    if bool(d.get("link_access")) != bool(origin):
        sys.exit("Service mode differs from config. Check/restart the service.")
    print("Share URL (no password):" if origin else "Authenticated:", origin or url, "| DPPG:", d["membrane_templates"]["dppg"]["found"],
          "| GROMACS:", d["gromacs_found"], "| HighFold2 configured:", d["highfold2"]["found"],
          "| Slurm enabled:", d["slurm"]["enabled"])
PY
}

case "${1:-help}" in
    configure) configure ;;
    check) load_config; check ;;
    serve) load_config; exec "$PYTHON_BIN" -u "$app/server.py" ;;
    probe)
        load_config
        for attempt in 1 2 3 4; do if probe 2>/dev/null; then exit 0; fi; sleep 1; done
        probe ;;
    link)
        load_config
        origin=$("$PYTHON_BIN" link_access.py "${2:-}" "$PEPTIDE_MD_PORT")
        tmp=$(mktemp "$conf/.link.XXXXXX")
        printf 'PEPTIDE_MD_LINK_URL=%q\n' "$origin" > "$tmp"
        mv "$tmp" "$conf/link.env"
        echo "Configured: $origin ; restart $unit when no website build is active." ;;
    private)
        load_config
        # Leave site.env, the private credentials and both sets of results untouched.
        printf 'PEPTIDE_MD_LINK_URL=\n' > "$conf/link.env"
        echo "Password mode configured; restart $unit when no website build is active." ;;
    install)
        load_config
        check
        # Keep systemd substitutions and quoting out of the generated ExecStart.
        [[ "$app" =~ ^/[[:alnum:]_./-]+$ ]] || { echo "Install under a simple absolute path." >&2; exit 1; }
        systemctl --user show-environment > /dev/null || { echo "No user service manager; ask your administrator." >&2; exit 1; }
        unitdir="$HOME/.config/systemd/user"
        mkdir -p "$unitdir"
        printf '%s\n' '[Unit]' 'Description=Peptide MD Builder (lab)' '[Service]' \
          "ExecStart=/bin/bash $app/deploy/workstation.sh serve" 'UMask=0077' \
          'Restart=on-failure' 'RestartSec=5' '[Install]' 'WantedBy=default.target' > "$unitdir/$unit"
        systemctl --user daemon-reload
        systemctl --user enable --now "$unit"
        for attempt in 1 2 3 4 5; do
            if probe 2>/dev/null; then exit 0; fi
            sleep 1
        done
        echo "Health check failed. Inspect: journalctl --user -u $unit -n 50" >&2
        exit 1 ;;
    *) echo "Usage: bash deploy/workstation.sh {configure|check|serve|install|probe|link [LAN_IP or https://domain]|private}"; exit 2 ;;
esac

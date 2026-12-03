#!/usr/bin/env bash
set -Eeuo pipefail

# A resumable CHARMM-GUI-style DPPG workflow. The production stage is one
# continuous trajectory (step7_200.xtc by default), not 200 one-ns segments.
GMX="${GMX:-gmx_mpi}"
GPU_ID="${GPU_ID:-}"
THREADS="${THREADS:-2}"
PROD_NS="${PROD_NS:-200}"
MAXWARN_MIN="${MAXWARN_MIN:-1}"
MAXWARN_EQUIL="${MAXWARN_EQUIL:-0}"
MAXWARN_PROD="${MAXWARN_PROD:-0}"

unset DISPLAY XAUTHORITY || true

run_mdrun() {
    local prefix="$1"
    local mode="$2"
    local args=(-v -deffnm "$prefix" -ntomp "$THREADS")
    if [[ "$mode" == "cpu" ]]; then
        args+=(-nb cpu -bonded cpu -pme cpu)
    else
        args+=(-nb gpu -bonded gpu -pme gpu -update gpu)
        if [[ -n "$GPU_ID" ]]; then
            args+=(-gpu_id "$GPU_ID")
        fi
    fi
    if [[ -f "${prefix}.cpt" && ! -f "${prefix}.gro" ]]; then
        args+=(-cpi "${prefix}.cpt" -append)
    fi
    "$GMX" mdrun "${args[@]}"
}

prepare_production_mdp() {
    local duration_ns="$1"
    local target="step7_production_${duration_ns}ns.mdp"
    python3 - "$duration_ns" step7_production.mdp "$target" <<'PY'
import sys
from pathlib import Path

duration_ns = float(sys.argv[1])
source = Path(sys.argv[2])
target = Path(sys.argv[3])
text = source.read_text()
dt = 0.002
for raw in text.splitlines():
    content = raw.split(";", 1)[0].strip()
    if "=" not in content:
        continue
    key, value = (part.strip() for part in content.split("=", 1))
    if key.lower() == "dt":
        dt = float(value.split()[0])
        break
if duration_ns <= 0 or dt <= 0:
    raise SystemExit("PROD_NS and dt must both be positive")
nsteps = int(round(duration_ns * 1000.0 / dt))
lines = []
replaced = False
for raw in text.splitlines():
    content = raw.split(";", 1)[0].strip()
    if "=" in content and content.split("=", 1)[0].strip().lower() == "nsteps":
        lines.append(f"nsteps                  = {nsteps}")
        replaced = True
    else:
        lines.append(raw)
if not replaced:
    lines.append(f"nsteps                  = {nsteps}")
target.write_text("\n".join(lines) + "\n")
print(f"Prepared {target}: {duration_ns:g} ns, dt={dt:g} ps, nsteps={nsteps}")
PY
}

if [[ ! -f step6.0_minimization.gro ]]; then
    echo "[1/3] Energy minimization"
    "$GMX" grompp \
        -f step6.0_minimization.mdp \
        -c system_ions.gro -r system_ions.gro \
        -p topol.top -n index.ndx \
        -o step6.0_minimization.tpr \
        -maxwarn "$MAXWARN_MIN"
    # Steepest descent is not a dynamical integrator, so it runs on CPU.
    run_mdrun step6.0_minimization cpu
else
    echo "[1/3] Energy minimization already complete"
fi

mapfile -t EQUIL_MDPS < <(
    find . -maxdepth 1 -type f -name 'step6.*_equilibration.mdp' -print \
        | sed 's#^./##' | sort -V
)
if [[ "${#EQUIL_MDPS[@]}" -eq 0 ]]; then
    echo "ERROR: no step6.*_equilibration.mdp files found" >&2
    exit 1
fi

echo "[2/3] Restrained equilibration with progressive release (${#EQUIL_MDPS[@]} stages)"
previous="step6.0_minimization"
for mdp in "${EQUIL_MDPS[@]}"; do
    current="${mdp%.mdp}"
    if [[ -f "${current}.gro" && -f "${current}.cpt" ]]; then
        echo "  ${current} already complete"
        previous="$current"
        continue
    fi
    args=(
        -f "$mdp" -c "${previous}.gro" -r system_ions.gro
        -p topol.top -n index.ndx -o "${current}.tpr"
        -maxwarn "$MAXWARN_EQUIL"
    )
    if [[ "$previous" != "step6.0_minimization" ]]; then
        args+=(-t "${previous}.cpt")
    fi
    "$GMX" grompp "${args[@]}"
    run_mdrun "$current" gpu
    previous="$current"
done

production_tag="${PROD_NS//./p}"
production_prefix="step7_${production_tag}"
echo "[3/3] Single continuous production: ${PROD_NS} ns -> ${production_prefix}.xtc"
if [[ -f "${production_prefix}.gro" && -f "${production_prefix}.cpt" && -f "${production_prefix}.xtc" ]]; then
    echo "  ${production_prefix} already complete"
else
    prepare_production_mdp "$PROD_NS"
    "$GMX" grompp \
        -f "step7_production_${PROD_NS}ns.mdp" \
        -c "${previous}.gro" -t "${previous}.cpt" \
        -p topol.top -n index.ndx \
        -o "${production_prefix}.tpr" \
        -maxwarn "$MAXWARN_PROD"
    run_mdrun "$production_prefix" gpu
fi

echo "DPPG workflow complete: ${production_prefix}.xtc"

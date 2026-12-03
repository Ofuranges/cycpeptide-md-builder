#!/usr/bin/env bash
set -euo pipefail

GMX="${GMX:-gmx_mpi}"
GPU_ID="${GPU_ID:-0}"
THREADS="${THREADS:-2}"
PROD_SEGMENTS="${PROD_SEGMENTS:-20}"

run_gpu_md() {
    local prefix="$1"
    local use_update="$2"
    local args=(-v -deffnm "$prefix" -nb gpu -bonded gpu -pme gpu -gpu_id "$GPU_ID" -ntomp "$THREADS")
    if [[ "$use_update" == "yes" ]]; then
        args+=(-update gpu)
    fi
    if [[ -f "${prefix}.cpt" && ! -f "${prefix}.gro" ]]; then
        args+=(-cpi "${prefix}.cpt" -append)
    fi
    "$GMX" mdrun "${args[@]}"
}

run_cpu_minimization() {
    local prefix="$1"
    local args=(-v -deffnm "$prefix" -nb cpu -bonded cpu -pme cpu -ntomp "$THREADS")
    if [[ -f "${prefix}.cpt" && ! -f "${prefix}.gro" ]]; then
        args+=(-cpi "${prefix}.cpt" -append)
    fi
    "$GMX" mdrun "${args[@]}"
}

if [[ ! -f step6.0_minimization.gro ]]; then
    echo "[1/3] Energy minimization"
    "$GMX" grompp \
        -f step6.0_minimization.mdp -c system_ions.gro -r system_ions.gro \
        -p topol.top -n index.ndx -o step6.0_minimization.tpr
    # Steepest descent is non-dynamical; GPU PME and bonded offload are unsupported.
    run_cpu_minimization step6.0_minimization
else
    echo "[1/3] Energy minimization already complete"
fi

echo "[2/3] Six-stage equilibration"
for stage in 1 2 3 4 5 6; do
    current="step6.${stage}_equilibration"
    if [[ -f "${current}.gro" && -f "${current}.cpt" ]]; then
        echo "  ${current} already complete"
        continue
    fi
    if [[ "$stage" -eq 1 ]]; then
        previous="step6.0_minimization"
        "$GMX" grompp \
            -f "${current}.mdp" -c "${previous}.gro" -r system_ions.gro \
            -p topol.top -n index.ndx -o "${current}.tpr"
    else
        previous="step6.$((stage - 1))_equilibration"
        "$GMX" grompp \
            -f "${current}.mdp" -c "${previous}.gro" -t "${previous}.cpt" \
            -r system_ions.gro -p topol.top -n index.ndx -o "${current}.tpr"
    fi
    run_gpu_md "$current" yes
done

echo "[3/3] Production: ${PROD_SEGMENTS} x 1 ns"
for segment in $(seq 1 "$PROD_SEGMENTS"); do
    current="step7_${segment}"
    if [[ -f "${current}.gro" && -f "${current}.cpt" && -f "${current}.xtc" ]]; then
        echo "  ${current} already complete"
        continue
    fi
    if [[ "$segment" -eq 1 ]]; then
        previous="step6.6_equilibration"
    else
        previous="step7_$((segment - 1))"
    fi
    "$GMX" grompp \
        -f step7_production.mdp -c "${previous}.gro" -t "${previous}.cpt" \
        -p topol.top -n index.ndx -o "${current}.tpr"
    run_gpu_md "$current" yes
done

echo "${PROD_SEGMENTS} ns workflow complete."

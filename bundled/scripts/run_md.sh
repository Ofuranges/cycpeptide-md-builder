#!/usr/bin/env bash
set -euo pipefail

GMX="${GMX:-gmx_mpi}"
MDRUN_ARGS="${MDRUN_ARGS:-}"
PROD_SEGMENTS="${PROD_SEGMENTS:-100}"

run_mdrun() {
    local prefix="$1"
    # shellcheck disable=SC2086
    "${GMX}" mdrun -v -deffnm "${prefix}" ${MDRUN_ARGS}
}

echo "[1/3] Energy minimization"
"${GMX}" grompp \
    -f step6.0_minimization.mdp \
    -c system_ions.gro \
    -r system_ions.gro \
    -p topol.top \
    -n index.ndx \
    -o step6.0_minimization.tpr
run_mdrun step6.0_minimization

echo "[2/3] Six-stage equilibration"
for stage in 1 2 3 4 5 6; do
    current="step6.${stage}_equilibration"
    if [[ "${stage}" -eq 1 ]]; then
        previous="step6.0_minimization"
        "${GMX}" grompp \
            -f "${current}.mdp" \
            -c "${previous}.gro" \
            -r system_ions.gro \
            -p topol.top \
            -n index.ndx \
            -o "${current}.tpr"
    else
        previous="step6.$((stage - 1))_equilibration"
        "${GMX}" grompp \
            -f "${current}.mdp" \
            -c "${previous}.gro" \
            -t "${previous}.cpt" \
            -r system_ions.gro \
            -p topol.top \
            -n index.ndx \
            -o "${current}.tpr"
    fi
    run_mdrun "${current}"
done

echo "[3/3] Production: ${PROD_SEGMENTS} x 1 ns"
for segment in $(seq 1 "${PROD_SEGMENTS}"); do
    current="step7_${segment}"
    if [[ "${segment}" -eq 1 ]]; then
        previous="step6.6_equilibration"
    else
        previous="step7_$((segment - 1))"
    fi
    "${GMX}" grompp \
        -f step7_production.mdp \
        -c "${previous}.gro" \
        -t "${previous}.cpt" \
        -p topol.top \
        -n index.ndx \
        -o "${current}.tpr"
    run_mdrun "${current}"
done

echo "Done."


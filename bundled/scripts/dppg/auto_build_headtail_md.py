#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import sys
import tempfile
from collections import Counter
from pathlib import Path

from auto_build_md import (
    GroAtom,
    LIPIDS,
    adapt_mdp,
    apply_peptide_posres_macros,
    apply_peptide_posres_relaxation_to_mdps,
    copy_peptide_itps,
    count_molecules,
    membrane_center_z,
    minimum_distance,
    read_gro,
    remove_overlapping_solvent,
    renumber_and_append,
    resolve_forcefield_dir,
    run,
    write_gro,
    write_index,
)


STANDARD_AA = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "HSD",
    "HSE",
    "HSP",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}

FIRST_TERMINAL_H_NAMES = {"H1", "H2", "H3", "HT1", "HT2", "HT3"}
LAST_TERMINAL_O_NAMES = {"OXT", "OT1", "OT2"}
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OT1", "OT2", "OXT", "NT"}
POSITIVE_FACE_ATOMS = {
    "ARG": {"NE", "CZ", "NH1", "NH2"},
    "LYS": {"NZ"},
    "HSP": {"ND1", "NE2"},
}
HYDROPHOBIC_FACE_RESIDUES = {
    "ALA",
    "VAL",
    "ILE",
    "LEU",
    "MET",
    "PHE",
    "TRP",
    "TYR",
    "PRO",
    "CYS",
}


def pdb_atom_key(line: str) -> tuple[str, int, str]:
    return line[21:22], int(line[22:26]), line[17:20].strip().upper()


def pdb_xyz(line: str) -> tuple[float, float, float]:
    return float(line[30:38]), float(line[38:46]), float(line[46:54])


def pdb_element(line: str) -> str:
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if element:
        return element
    atom_name = re.sub(r"[^A-Za-z]", "", line[12:16]).upper()
    if atom_name.startswith(("CL", "BR")):
        return atom_name[:2]
    return atom_name[:1]


def collect_first_model_atoms(path: Path) -> list[str]:
    atoms = []
    in_first_model = False
    saw_model = False
    for raw in path.read_text(errors="replace").splitlines():
        if raw.startswith("MODEL"):
            if saw_model:
                break
            saw_model = True
            in_first_model = True
            continue
        if raw.startswith("ENDMDL"):
            break
        if saw_model and not in_first_model:
            continue
        if not raw.startswith(("ATOM  ", "HETATM")):
            continue
        line = raw.ljust(80)
        altloc = line[16:17]
        if altloc not in {" ", "A"}:
            continue
        if pdb_element(line) == "H":
            continue
        if line[12:16].strip().upper() == "OXT":
            continue
        # Remove alternate-location marks so pdb2gmx sees one unambiguous atom.
        atoms.append(line[:16] + " " + line[17:])
    return atoms


def ordered_residues(atom_lines: list[str]) -> list[tuple[str, int, str]]:
    residues = []
    previous = None
    for line in atom_lines:
        key = pdb_atom_key(line)
        if key != previous:
            residues.append(key)
            previous = key
    return residues


def atom_coordinate(
    atom_lines: list[str], residue: tuple[str, int, str], atom_name: str
) -> tuple[float, float, float]:
    matches = [
        pdb_xyz(line)
        for line in atom_lines
        if pdb_atom_key(line) == residue
        and line[12:16].strip().upper() == atom_name.upper()
    ]
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one {atom_name} atom in residue {residue}, found {len(matches)}."
        )
    return matches[0]


def close_sg_pairs(atom_lines: list[str], cutoff_a: float = 2.5) -> list[dict]:
    sulfurs = []
    for line in atom_lines:
        if (
            line[12:16].strip().upper() == "SG"
            and pdb_atom_key(line)[2] == "CYS"
        ):
            sulfurs.append((pdb_atom_key(line), pdb_xyz(line)))
    pairs = []
    for i, (first_residue, first_xyz) in enumerate(sulfurs):
        for second_residue, second_xyz in sulfurs[i + 1 :]:
            distance = math.dist(first_xyz, second_xyz)
            if distance <= cutoff_a:
                pairs.append(
                    {
                        "first_residue": first_residue,
                        "second_residue": second_residue,
                        "sg_sg_distance_A": distance,
                    }
                )
    return pairs


def prepare_headtail_pdb(
    source: Path,
    target: Path,
    max_terminal_distance_a: float,
) -> dict:
    atom_lines = collect_first_model_atoms(source)
    if not atom_lines:
        raise ValueError("No heavy ATOM/HETATM records were found in the peptide PDB.")

    residues = ordered_residues(atom_lines)
    if len(residues) < 3:
        raise ValueError("Head-to-tail topology generation requires at least three residues.")
    chains = {residue[0] for residue in residues}
    if len(chains) != 1:
        raise ValueError(
            f"Expected one peptide chain, found chain IDs: {sorted(chains)}."
        )
    unsupported = sorted(
        {residue[2] for residue in residues if residue[2] not in STANDARD_AA}
    )
    if unsupported:
        raise ValueError(
            "Unsupported/non-standard residue names for automatic pdb2gmx processing: "
            + ", ".join(unsupported)
        )

    for residue in residues:
        atom_names = {
            line[12:16].strip().upper()
            for line in atom_lines
            if pdb_atom_key(line) == residue
        }
        missing = {"N", "CA", "C", "O"}.difference(atom_names)
        if missing:
            raise ValueError(f"Residue {residue} is missing backbone atoms: {sorted(missing)}")

    first_residue = residues[0]
    last_residue = residues[-1]
    first_n = atom_coordinate(atom_lines, first_residue, "N")
    last_c = atom_coordinate(atom_lines, last_residue, "C")
    terminal_distance = math.dist(first_n, last_c)
    if not 0.50 < terminal_distance < 2.50:
        raise ValueError(
            f"Terminal C-N distance is {terminal_distance:.3f} A, outside the GROMACS "
            "ring-detection window of 0.50-2.50 A. Supply a structurally closed cyclic "
            "peptide PDB; a linear AlphaFold PDB cannot be made reliable by adding only "
            "one topology bond."
        )
    if terminal_distance > max_terminal_distance_a:
        raise ValueError(
            f"Terminal C-N distance is {terminal_distance:.3f} A, above the configured "
            f"quality limit {max_terminal_distance_a:.3f} A. Relax or remodel the cyclic "
            "peptide structure before building the membrane system."
        )

    output_lines = []
    serial = 1
    for line in atom_lines:
        line = f"{line[:6]}{serial:5d}{line[11:]}"
        output_lines.append(line.rstrip())
        serial += 1
    output_lines.extend(["TER", "END"])
    target.write_text("\n".join(output_lines) + "\n")

    return {
        "residue_count": len(residues),
        "chain_id": next(iter(chains)),
        "first_residue": first_residue,
        "last_residue": last_residue,
        "terminal_c_to_n_distance_A": terminal_distance,
        "ideal_geometry_warning": not 1.15 <= terminal_distance <= 1.55,
        "removed_input_hydrogens": True,
        "removed_terminal_OXT": True,
        "close_cysteine_sg_pairs": close_sg_pairs(atom_lines),
    }


def parse_itp_sections(path: Path) -> dict[str, list[list[str]]]:
    sections: dict[str, list[list[str]]] = {}
    section = None
    for raw in path.read_text().splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            section = line.strip("[] ").lower()
            sections.setdefault(section, [])
            continue
        if section:
            sections[section].append(line.split())
    return sections


def integer_prefix(fields: list[str], count: int) -> list[int] | None:
    if len(fields) < count:
        return None
    try:
        return [int(value) for value in fields[:count]]
    except ValueError:
        return None


def verify_headtail_topology(itp_path: Path) -> dict:
    sections = parse_itp_sections(itp_path)
    atoms = {}
    residues: dict[int, dict[str, int]] = {}
    charge = 0.0
    for fields in sections.get("atoms", []):
        if len(fields) < 7:
            continue
        atom_id = int(fields[0])
        residue_number = int(fields[2])
        residue_name = fields[3]
        atom_name = fields[4]
        charge += float(fields[6])
        atoms[atom_id] = {
            "residue_number": residue_number,
            "residue_name": residue_name,
            "atom_name": atom_name,
        }
        residues.setdefault(residue_number, {})[atom_name.upper()] = atom_id

    if len(residues) < 3:
        raise ValueError("Generated peptide topology contains fewer than three residues.")
    first_residue = min(residues)
    last_residue = max(residues)
    if "N" not in residues[first_residue] or "C" not in residues[last_residue]:
        raise ValueError("Could not identify first-residue N and last-residue C in peptide.itp.")
    first_n = residues[first_residue]["N"]
    last_c = residues[last_residue]["C"]
    closure_pair = tuple(sorted((first_n, last_c)))

    bonds = set()
    for fields in sections.get("bonds", []):
        ids = integer_prefix(fields, 2)
        if ids:
            bonds.add(tuple(sorted(ids)))
    if closure_pair not in bonds:
        raise ValueError(
            "No last-residue C to first-residue N bond was found in peptide.itp. "
            "pdb2gmx did not recognize the structure as head-to-tail cyclic."
        )

    def count_cross_terms(section: str, atom_count: int) -> int:
        count = 0
        for fields in sections.get(section, []):
            ids = integer_prefix(fields, atom_count)
            if ids and first_n in ids and last_c in ids:
                count += 1
        return count

    closure_angles = count_cross_terms("angles", 3)
    closure_dihedrals = count_cross_terms("dihedrals", 4)
    closure_cmaps = count_cross_terms("cmap", 5)
    if closure_angles < 2:
        raise ValueError(
            f"Only {closure_angles} angle terms cross the head-to-tail bond; expected at least 2."
        )
    if closure_dihedrals < 1:
        raise ValueError(
            "No dihedral terms cross the head-to-tail bond; cyclic bonded terms are incomplete."
        )

    first_atom_names = set(residues[first_residue])
    last_atom_names = set(residues[last_residue])
    first_terminal_atoms = sorted(first_atom_names.intersection(FIRST_TERMINAL_H_NAMES))
    last_terminal_atoms = sorted(last_atom_names.intersection(LAST_TERMINAL_O_NAMES))
    if first_terminal_atoms or last_terminal_atoms:
        raise ValueError(
            "Charged/linear terminal patch atoms remain in the generated topology: "
            f"first={first_terminal_atoms}, last={last_terminal_atoms}."
        )
    integer_deviation = abs(charge - round(charge))
    if integer_deviation > 0.05:
        raise ValueError(
            f"Peptide topology charge is {charge:.5f}, which is not close to an integer. "
            "Check residue protonation and cyclic terminal patching."
        )

    return {
        "first_residue_number": first_residue,
        "last_residue_number": last_residue,
        "first_n_atom": first_n,
        "last_c_atom": last_c,
        "headtail_c_n_bond_present": True,
        "closure_angle_terms": closure_angles,
        "closure_dihedral_terms": closure_dihedrals,
        "closure_cmap_terms": closure_cmaps,
        "terminal_patch_atoms_absent": True,
        "peptide_total_charge": charge,
        "peptide_total_charge_nearest_integer": int(round(charge)),
        "peptide_total_charge_integer_deviation": integer_deviation,
    }


def write_headtail_topology(
    path: Path,
    forcefield: str,
    molecule_counts: Counter,
    peptide_molecule: str,
) -> None:
    lines = [
        "; Automatically assembled from a CHARMM-GUI DPPG template",
        f'#include "{forcefield}.ff/forcefield.itp"',
        '#include "toppar/DPPG.itp"',
        '#include "toppar/POT.itp"',
        '#include "toppar/CLA.itp"',
        '#include "toppar/TIP3.itp"',
        '#include "peptide.itp"',
        "",
        "[ system ]",
        "DPPG membrane with head-to-tail cyclic peptide",
        "",
        "[ molecules ]",
        "; Compound        #mols",
    ]
    for molecule in ("DPPG", "POT", "CLA", "TIP3"):
        lines.append(f"{molecule:<18s}{molecule_counts.get(molecule, 0)}")
    lines.append(f"{peptide_molecule:<18s}1")
    path.write_text("\n".join(lines) + "\n")


def rotate_peptide(
    atoms: list[GroAtom],
    rotation_x_deg: float,
    rotation_y_deg: float,
    rotation_z_deg: float,
) -> list[GroAtom]:
    center = (
        sum(atom.x for atom in atoms) / len(atoms),
        sum(atom.y for atom in atoms) / len(atoms),
        sum(atom.z for atom in atoms) / len(atoms),
    )
    rx, ry, rz = map(
        math.radians, (rotation_x_deg, rotation_y_deg, rotation_z_deg)
    )
    cx, sx = math.cos(rx), math.sin(rx)
    cy, sy = math.cos(ry), math.sin(ry)
    cz, sz = math.cos(rz), math.sin(rz)

    rotated = []
    for atom in atoms:
        x0 = atom.x - center[0]
        y0 = atom.y - center[1]
        z0 = atom.z - center[2]

        x1 = x0
        y1 = cx * y0 - sx * z0
        z1 = sx * y0 + cx * z0

        x2 = cy * x1 + sy * z1
        y2 = y1
        z2 = -sy * x1 + cy * z1

        x3 = cz * x2 - sz * y2
        y3 = sz * x2 + cz * y2
        z3 = z2
        rotated.append(
            GroAtom(
                atom.resid,
                atom.resname,
                atom.atomname,
                atom.atomnr,
                x3,
                y3,
                z3,
            )
        )
    return rotated


def dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(
    a: tuple[float, float, float], b: tuple[float, float, float]
) -> tuple[float, float, float]:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def norm(v: tuple[float, float, float]) -> float:
    return math.sqrt(dot(v, v))


def normalize(v: tuple[float, float, float]) -> tuple[float, float, float]:
    length = norm(v)
    if length < 1e-12:
        raise ValueError("Cannot normalize a near-zero vector.")
    return (v[0] / length, v[1] / length, v[2] / length)


def matrix_vector(
    matrix: list[list[float]], vector: tuple[float, float, float]
) -> tuple[float, float, float]:
    return (
        matrix[0][0] * vector[0]
        + matrix[0][1] * vector[1]
        + matrix[0][2] * vector[2],
        matrix[1][0] * vector[0]
        + matrix[1][1] * vector[1]
        + matrix[1][2] * vector[2],
        matrix[2][0] * vector[0]
        + matrix[2][1] * vector[1]
        + matrix[2][2] * vector[2],
    )


def matmul(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
    return [
        [sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def rotation_matrix_z(rotation_z_deg: float) -> list[list[float]]:
    theta = math.radians(rotation_z_deg)
    c, s = math.cos(theta), math.sin(theta)
    return [
        [c, -s, 0.0],
        [s, c, 0.0],
        [0.0, 0.0, 1.0],
    ]


def rotation_matrix_x(rotation_x_deg: float) -> list[list[float]]:
    theta = math.radians(rotation_x_deg)
    c, s = math.cos(theta), math.sin(theta)
    return [
        [1.0, 0.0, 0.0],
        [0.0, c, -s],
        [0.0, s, c],
    ]


def rotation_matrix_from_vectors(
    source: tuple[float, float, float], target: tuple[float, float, float]
) -> list[list[float]]:
    a = normalize(source)
    b = normalize(target)
    v = cross(a, b)
    c = max(-1.0, min(1.0, dot(a, b)))
    s = norm(v)
    if s < 1e-12:
        if c > 0.0:
            return [
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ]
        helper = (1.0, 0.0, 0.0) if abs(a[0]) < 0.9 else (0.0, 1.0, 0.0)
        x, y, z = normalize(cross(a, helper))
        return [
            [2 * x * x - 1, 2 * x * y, 2 * x * z],
            [2 * y * x, 2 * y * y - 1, 2 * y * z],
            [2 * z * x, 2 * z * y, 2 * z * z - 1],
        ]

    vx = [
        [0.0, -v[2], v[1]],
        [v[2], 0.0, -v[0]],
        [-v[1], v[0], 0.0],
    ]
    vx2 = matmul(vx, vx)
    factor = (1.0 - c) / (s * s)
    return [
        [
            (1.0 if i == j else 0.0) + vx[i][j] + vx2[i][j] * factor
            for j in range(3)
        ]
        for i in range(3)
    ]


def covariance_matrix(atoms: list[GroAtom]) -> list[list[float]]:
    coords = [(atom.x, atom.y, atom.z) for atom in atoms]
    center = (
        sum(x for x, _, _ in coords) / len(coords),
        sum(y for _, y, _ in coords) / len(coords),
        sum(z for _, _, z in coords) / len(coords),
    )
    matrix = [[0.0, 0.0, 0.0] for _ in range(3)]
    for x, y, z in coords:
        shifted = (x - center[0], y - center[1], z - center[2])
        for i in range(3):
            for j in range(3):
                matrix[i][j] += shifted[i] * shifted[j]
    scale = max(1, len(coords) - 1)
    return [[value / scale for value in row] for row in matrix]


def jacobi_eigenvectors_3x3(
    matrix: list[list[float]],
) -> list[tuple[float, tuple[float, float, float]]]:
    a = [row[:] for row in matrix]
    v = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
    for _ in range(60):
        p, q = 0, 1
        max_value = abs(a[p][q])
        for i, j in ((0, 2), (1, 2)):
            if abs(a[i][j]) > max_value:
                p, q = i, j
                max_value = abs(a[i][j])
        if max_value < 1e-12:
            break
        tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
        t = math.copysign(1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau)), tau)
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c

        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = 0.0
        a[q][p] = 0.0
        for r in range(3):
            if r in (p, q):
                continue
            arp, arq = a[r][p], a[r][q]
            a[r][p] = c * arp - s * arq
            a[p][r] = a[r][p]
            a[r][q] = s * arp + c * arq
            a[q][r] = a[r][q]
        for r in range(3):
            vrp, vrq = v[r][p], v[r][q]
            v[r][p] = c * vrp - s * vrq
            v[r][q] = s * vrp + c * vrq

    eigenpairs = []
    for i in range(3):
        eigenpairs.append((a[i][i], normalize((v[0][i], v[1][i], v[2][i]))))
    return sorted(eigenpairs, key=lambda item: item[0])


def rotate_peptide_with_matrix(
    atoms: list[GroAtom], matrix: list[list[float]]
) -> list[GroAtom]:
    center = (
        sum(atom.x for atom in atoms) / len(atoms),
        sum(atom.y for atom in atoms) / len(atoms),
        sum(atom.z for atom in atoms) / len(atoms),
    )
    rotated = []
    for atom in atoms:
        shifted = (atom.x - center[0], atom.y - center[1], atom.z - center[2])
        x, y, z = matrix_vector(matrix, shifted)
        rotated.append(
            GroAtom(
                atom.resid,
                atom.resname,
                atom.atomname,
                atom.atomnr,
                x,
                y,
                z,
            )
        )
    return rotated


def positive_face_metric(atoms: list[GroAtom]) -> dict[str, float | int | None]:
    positive_z = [
        atom.z
        for atom in atoms
        if atom.atomname in POSITIVE_FACE_ATOMS.get(atom.resname, set())
    ]
    if not positive_z:
        return {
            "positive_face_atom_count": 0,
            "positive_face_mean_z_nm": None,
            "other_sidechain_mean_z_nm": None,
            "positive_face_minus_other_sidechain_z_nm": None,
        }
    sidechain_other_z = [
        atom.z
        for atom in atoms
        if atom.atomname not in BACKBONE_ATOMS
        and atom.atomname not in POSITIVE_FACE_ATOMS.get(atom.resname, set())
    ]
    positive_mean = sum(positive_z) / len(positive_z)
    other_mean = (
        sum(sidechain_other_z) / len(sidechain_other_z) if sidechain_other_z else None
    )
    delta = positive_mean if other_mean is None else positive_mean - other_mean
    return {
        "positive_face_atom_count": len(positive_z),
        "positive_face_mean_z_nm": positive_mean,
        "other_sidechain_mean_z_nm": other_mean,
        "positive_face_minus_other_sidechain_z_nm": delta,
    }


def hydrophobic_face_metric(atoms: list[GroAtom]) -> dict[str, float | int | None]:
    hydrophobic_z = [
        atom.z
        for atom in atoms
        if atom.resname in HYDROPHOBIC_FACE_RESIDUES
        and atom.atomname not in BACKBONE_ATOMS
    ]
    if not hydrophobic_z:
        return {
            "hydrophobic_face_atom_count": 0,
            "hydrophobic_face_mean_z_nm": None,
            "hydrophilic_or_other_sidechain_mean_z_nm": None,
            "hydrophobic_minus_hydrophilic_z_nm": None,
        }
    other_sidechain_z = [
        atom.z
        for atom in atoms
        if atom.atomname not in BACKBONE_ATOMS
        and atom.resname not in HYDROPHOBIC_FACE_RESIDUES
    ]
    hydrophobic_mean = sum(hydrophobic_z) / len(hydrophobic_z)
    other_mean = (
        sum(other_sidechain_z) / len(other_sidechain_z) if other_sidechain_z else None
    )
    delta = hydrophobic_mean if other_mean is None else hydrophobic_mean - other_mean
    return {
        "hydrophobic_face_atom_count": len(hydrophobic_z),
        "hydrophobic_face_mean_z_nm": hydrophobic_mean,
        "hydrophilic_or_other_sidechain_mean_z_nm": other_mean,
        "hydrophobic_minus_hydrophilic_z_nm": delta,
    }


def orient_positive_face_toward_membrane(
    atoms: list[GroAtom],
) -> tuple[list[GroAtom], dict]:
    current_metric = positive_face_metric(atoms)
    if current_metric["positive_face_atom_count"] == 0:
        return atoms, {
            "charge_face_to_membrane_requested": True,
            "charge_face_selection_available": False,
            "charge_face_flip_x_180_applied": False,
            **current_metric,
        }
    flipped = rotate_peptide_with_matrix(atoms, rotation_matrix_x(180.0))
    flipped_metric = positive_face_metric(flipped)
    current_delta = float(current_metric["positive_face_minus_other_sidechain_z_nm"])
    flipped_delta = float(flipped_metric["positive_face_minus_other_sidechain_z_nm"])
    if flipped_delta < current_delta:
        return flipped, {
            "charge_face_to_membrane_requested": True,
            "charge_face_selection_available": True,
            "charge_face_flip_x_180_applied": True,
            **flipped_metric,
        }
    return atoms, {
        "charge_face_to_membrane_requested": True,
        "charge_face_selection_available": True,
        "charge_face_flip_x_180_applied": False,
        **current_metric,
    }


def orient_hydrophobic_face_toward_membrane(
    atoms: list[GroAtom],
) -> tuple[list[GroAtom], dict]:
    current_metric = hydrophobic_face_metric(atoms)
    if current_metric["hydrophobic_face_atom_count"] == 0:
        return atoms, {
            "hydrophobic_face_to_membrane_requested": True,
            "hydrophobic_face_selection_available": False,
            "hydrophobic_face_flip_x_180_applied": False,
            **current_metric,
        }
    flipped = rotate_peptide_with_matrix(atoms, rotation_matrix_x(180.0))
    flipped_metric = hydrophobic_face_metric(flipped)
    current_delta = float(current_metric["hydrophobic_minus_hydrophilic_z_nm"])
    flipped_delta = float(flipped_metric["hydrophobic_minus_hydrophilic_z_nm"])
    if flipped_delta < current_delta:
        return flipped, {
            "hydrophobic_face_to_membrane_requested": True,
            "hydrophobic_face_selection_available": True,
            "hydrophobic_face_flip_x_180_applied": True,
            **flipped_metric,
        }
    return atoms, {
        "hydrophobic_face_to_membrane_requested": True,
        "hydrophobic_face_selection_available": True,
        "hydrophobic_face_flip_x_180_applied": False,
        **current_metric,
    }


def rotate_peptide_parallel_to_membrane(
    atoms: list[GroAtom], rotation_z_deg: float, mode: str
) -> tuple[list[GroAtom], dict]:
    eigenpairs = jacobi_eigenvectors_3x3(covariance_matrix(atoms))
    smallest_axis = eigenpairs[0][1]
    largest_axis = eigenpairs[-1][1]
    if mode == "principal_plane_parallel":
        alignment = rotation_matrix_from_vectors(smallest_axis, (0.0, 0.0, 1.0))
        aligned_axis = matrix_vector(alignment, smallest_axis)
        description = "best_fit_peptide_plane_parallel_to_membrane"
    elif mode == "principal_axis_parallel":
        alignment = rotation_matrix_from_vectors(largest_axis, (1.0, 0.0, 0.0))
        aligned_axis = matrix_vector(alignment, largest_axis)
        description = "longest_principal_axis_parallel_to_membrane"
    else:
        raise ValueError(f"Unknown parallel orientation mode: {mode}")
    rotated = rotate_peptide_with_matrix(
        atoms, matmul(rotation_matrix_z(rotation_z_deg), alignment)
    )
    return rotated, {
        "orientation_mode": mode,
        "orientation_description": description,
        "principal_eigenvalues": [value for value, _ in eigenpairs],
        "source_smallest_principal_axis": list(smallest_axis),
        "source_largest_principal_axis": list(largest_axis),
        "aligned_reference_axis": list(aligned_axis),
    }


def coordinate_extents(atoms: list[GroAtom]) -> dict[str, float]:
    xs = [atom.x for atom in atoms]
    ys = [atom.y for atom in atoms]
    zs = [atom.z for atom in atoms]
    return {
        "min_x": min(xs),
        "max_x": max(xs),
        "min_y": min(ys),
        "max_y": max(ys),
        "min_z": min(zs),
        "max_z": max(zs),
        "span_x": max(xs) - min(xs),
        "span_y": max(ys) - min(ys),
        "span_z": max(zs) - min(zs),
    }


def upper_leaflet_phosphorus_z(lipid_atoms: list[GroAtom], membrane_z: float) -> float:
    phosphorus = [
        atom.z
        for atom in lipid_atoms
        if atom.resname in LIPIDS and atom.atomname == "P" and atom.z >= membrane_z
    ]
    if phosphorus:
        return sum(phosphorus) / len(phosphorus)
    all_phosphorus = [
        atom.z
        for atom in lipid_atoms
        if atom.resname in LIPIDS and atom.atomname == "P"
    ]
    if not all_phosphorus:
        raise ValueError("No DPPG phosphorus atoms found for membrane surface.")
    return max(all_phosphorus)


def translate_peptide(
    atoms: list[GroAtom], target: tuple[float, float, float]
) -> list[GroAtom]:
    return [
        GroAtom(
            atom.resid,
            atom.resname,
            atom.atomname,
            atom.atomnr,
            atom.x + target[0],
            atom.y + target[1],
            atom.z + target[2],
        )
        for atom in atoms
    ]


def orientation_grid(step_deg: float) -> list[tuple[float, float]]:
    values = []
    angle = 0.0
    while angle < 360.0 - 1e-9:
        values.append(round(angle, 8))
        angle += step_deg
    return [(rotation_x, rotation_y) for rotation_x in values for rotation_y in values]


def find_peptide_placement(
    peptide_atoms: list[GroAtom],
    lipid_atoms: list[GroAtom],
    box: tuple[float, float, float],
    membrane_z: float,
    requested_offset: float,
    rotation_z: float,
    rotation_x: float | None,
    rotation_y: float | None,
    auto_orient_step: float,
    auto_orient_candidates: int,
    min_lipid_distance: float,
    shift_step: float,
    placement_mode: str = "com_offset",
    lowest_atom_surface_distance: float | None = None,
    orientation_mode: str = "auto_min_z_span",
    charge_face_to_membrane: bool = False,
    hydrophobic_face_to_membrane: bool = False,
    box_margin: float = 0.15,
    allow_auto_min_z_fallback: bool = False,
) -> tuple[list[GroAtom], tuple[float, float, float], float, dict]:
    margin = box_margin
    if placement_mode not in {"com_offset", "com_to_upper_p", "lowest_atom_to_upper_p"}:
        raise ValueError(f"Unknown placement mode: {placement_mode}")
    if orientation_mode not in {
        "auto_min_z_span",
        "principal_plane_parallel",
        "principal_axis_parallel",
    }:
        raise ValueError(f"Unknown orientation mode: {orientation_mode}")
    membrane_surface_z = (
        upper_leaflet_phosphorus_z(lipid_atoms, membrane_z)
        if placement_mode in {"com_to_upper_p", "lowest_atom_to_upper_p"}
        else None
    )
    requested_lowest_distance = (
        requested_offset
        if lowest_atom_surface_distance is None
        else lowest_atom_surface_distance
    )
    manual_orientation = rotation_x is not None or rotation_y is not None
    if manual_orientation:
        orientation_candidates = [
            (
                rotation_x or 0.0,
                rotation_y or 0.0,
                rotate_peptide(
                    peptide_atoms, rotation_x or 0.0, rotation_y or 0.0, rotation_z
                ),
                {"orientation_mode": "manual"},
            )
        ]
    elif orientation_mode in {"principal_plane_parallel", "principal_axis_parallel"}:
        rotated, orientation_report = rotate_peptide_parallel_to_membrane(
            peptide_atoms, rotation_z, orientation_mode
        )
        orientation_candidates = [(None, None, rotated, orientation_report)]
    else:
        orientation_angles = orientation_grid(auto_orient_step)
        orientation_candidates = [
            (
                candidate_x,
                candidate_y,
                rotate_peptide(peptide_atoms, candidate_x, candidate_y, rotation_z),
                {"orientation_mode": "auto_min_z_span"},
            )
            for candidate_x, candidate_y in orientation_angles
        ]

    orientations = []
    for candidate_x, candidate_y, rotated, orientation_report in orientation_candidates:
        if hydrophobic_face_to_membrane:
            rotated, hydrophobic_face_report = orient_hydrophobic_face_toward_membrane(
                rotated
            )
            orientation_report = {**orientation_report, **hydrophobic_face_report}
        if charge_face_to_membrane:
            rotated, charge_face_report = orient_positive_face_toward_membrane(rotated)
            orientation_report = {**orientation_report, **charge_face_report}
        extents = coordinate_extents(rotated)
        if (
            box[0] / 2.0 + extents["min_x"] < margin
            or box[0] / 2.0 + extents["max_x"] > box[0] - margin
            or box[1] / 2.0 + extents["min_y"] < margin
            or box[1] / 2.0 + extents["max_y"] > box[1] - margin
            or extents["span_z"] > box[2] - 2.0 * margin
        ):
            continue
        orientations.append(
            (
                extents["span_z"],
                candidate_x,
                candidate_y,
                rotated,
                extents,
                orientation_report,
            )
        )

    if not orientations:
        raise ValueError("No tested peptide orientation fits inside the simulation box.")
    orientations.sort(key=lambda item: item[0])
    if not manual_orientation and orientation_mode == "auto_min_z_span":
        orientations = orientations[:auto_orient_candidates]

    attempted = []
    for _, candidate_x, candidate_y, rotated, extents, orientation_report in orientations:
        if placement_mode == "lowest_atom_to_upper_p":
            assert membrane_surface_z is not None
            requested_target_z = (
                membrane_surface_z + requested_lowest_distance - extents["min_z"]
            )
        elif placement_mode == "com_to_upper_p":
            assert membrane_surface_z is not None
            requested_target_z = membrane_surface_z + requested_offset
        else:
            requested_target_z = membrane_z + requested_offset
        minimum_target_z = margin - extents["min_z"]
        maximum_target_z = box[2] - margin - extents["max_z"]
        if placement_mode == "lowest_atom_to_upper_p":
            if requested_target_z < minimum_target_z - 1e-9:
                attempted.append(
                    {
                        "rotation_x_deg": candidate_x,
                        "rotation_y_deg": candidate_y,
                        "span_z_nm": extents["span_z"],
                        "requested_target_z_nm": requested_target_z,
                        "minimum_target_z_nm": minimum_target_z,
                        "reason": "fixed lowest-atom distance places peptide below box margin",
                    }
                )
                continue
            if requested_target_z > maximum_target_z + 1e-9:
                attempted.append(
                    {
                        "rotation_x_deg": candidate_x,
                        "rotation_y_deg": candidate_y,
                        "span_z_nm": extents["span_z"],
                        "requested_target_z_nm": requested_target_z,
                        "maximum_target_z_nm": maximum_target_z,
                        "membrane_surface_z_nm": membrane_surface_z,
                        "requested_lowest_atom_surface_distance_nm": requested_lowest_distance,
                        "box_z_nm": box[2],
                        "reason": "fixed lowest-atom distance does not fit above the membrane in this box",
                    }
                )
                continue
            target_z = requested_target_z
        else:
            target_z = min(requested_target_z, maximum_target_z)
            target_z = max(target_z, minimum_target_z)
        initial_target_z = target_z
        if target_z <= membrane_z:
            attempted.append(
                {
                    "rotation_x_deg": candidate_x,
                    "rotation_y_deg": candidate_y,
                    "span_z_nm": extents["span_z"],
                    "reason": "no room above membrane center",
                }
            )
            continue

        if placement_mode == "lowest_atom_to_upper_p":
            target = (box[0] / 2.0, box[1] / 2.0, target_z)
            placed = translate_peptide(rotated, target)
            lipid_distance = minimum_distance(placed, lipid_atoms, box)
            selected_lowest_distance = min(atom.z for atom in placed) - membrane_surface_z
            if lipid_distance >= min_lipid_distance:
                placement_report = {
                    "mode": (
                        "manual"
                        if manual_orientation
                        else orientation_report.get("orientation_mode", "automatic")
                    ),
                    "placement_metric": placement_mode,
                    "rotation_x_deg": candidate_x,
                    "rotation_y_deg": candidate_y,
                    "rotation_z_deg": rotation_z,
                    "oriented_span_x_nm": extents["span_x"],
                    "oriented_span_y_nm": extents["span_y"],
                    "oriented_span_z_nm": extents["span_z"],
                    "membrane_surface_z_nm": membrane_surface_z,
                    "requested_lowest_atom_surface_distance_nm": requested_lowest_distance,
                    "selected_lowest_atom_surface_distance_nm": selected_lowest_distance,
                    "requested_target_z_nm": requested_target_z,
                    "selected_target_z_nm": target_z,
                    "initial_target_z_nm": initial_target_z,
                    "initial_target_z_clamped_to_box": False,
                    "additional_upward_shift_nm": 0.0,
                    "box_boundary_margin_nm": margin,
                    "tested_orientation_count": len(orientations),
                    "attempted_orientations_before_success": len(attempted),
                    **orientation_report,
                }
                return placed, target, lipid_distance, placement_report
            attempted.append(
                {
                    "rotation_x_deg": candidate_x,
                    "rotation_y_deg": candidate_y,
                    "span_z_nm": extents["span_z"],
                    "membrane_surface_z_nm": membrane_surface_z,
                    "requested_lowest_atom_surface_distance_nm": requested_lowest_distance,
                    "selected_lowest_atom_surface_distance_nm": selected_lowest_distance,
                    "lipid_distance_nm": lipid_distance,
                    "reason": "fixed lowest-atom placement violates minimum lipid distance",
                }
            )
            continue

        best_distance = -1.0
        while target_z <= maximum_target_z + 1e-9:
            target = (box[0] / 2.0, box[1] / 2.0, target_z)
            placed = translate_peptide(rotated, target)
            lipid_distance = minimum_distance(placed, lipid_atoms, box)
            best_distance = max(best_distance, lipid_distance)
            if lipid_distance >= min_lipid_distance:
                placement_report = {
                    "mode": (
                        "manual"
                        if manual_orientation
                        else orientation_report.get("orientation_mode", "automatic")
                    ),
                    "placement_metric": placement_mode,
                    "rotation_x_deg": candidate_x,
                    "rotation_y_deg": candidate_y,
                    "rotation_z_deg": rotation_z,
                    "oriented_span_x_nm": extents["span_x"],
                    "oriented_span_y_nm": extents["span_y"],
                    "oriented_span_z_nm": extents["span_z"],
                    "requested_target_z_nm": requested_target_z,
                    "selected_target_z_nm": target_z,
                    "initial_target_z_nm": initial_target_z,
                    "initial_target_z_clamped_to_box": (
                        abs(initial_target_z - requested_target_z) > 1e-8
                    ),
                    "additional_upward_shift_nm": target_z - initial_target_z,
                    "tested_orientation_count": len(orientations),
                    "attempted_orientations_before_success": len(attempted),
                    **orientation_report,
                }
                return placed, target, lipid_distance, placement_report
            target_z += shift_step

        attempted.append(
            {
                "rotation_x_deg": candidate_x,
                "rotation_y_deg": candidate_y,
                "span_z_nm": extents["span_z"],
                "best_lipid_distance_nm": best_distance,
                "reason": "could not satisfy lipid distance before box boundary",
            }
        )

    failure_message = (
        "Could not find a peptide orientation and Z position that fit inside the box "
        f"and maintained at least {min_lipid_distance:.3f} nm from lipids. "
        f"Tested orientations: {attempted}"
    )
    if allow_auto_min_z_fallback and orientation_mode != "auto_min_z_span":
        try:
            placed, target, lipid_distance, placement_report = find_peptide_placement(
                peptide_atoms,
                lipid_atoms,
                box,
                membrane_z,
                requested_offset,
                rotation_z,
                rotation_x,
                rotation_y,
                auto_orient_step,
                auto_orient_candidates,
                min_lipid_distance,
                shift_step,
                placement_mode,
                lowest_atom_surface_distance,
                "auto_min_z_span",
                charge_face_to_membrane,
                hydrophobic_face_to_membrane,
                box_margin,
                False,
            )
        except ValueError as fallback_error:
            raise ValueError(
                failure_message
                + " Automatic minimum-Z-span orientation fallback also failed: "
                + str(fallback_error)
            ) from fallback_error
        placement_report.update(
            {
                "requested_orientation_mode": orientation_mode,
                "orientation_fallback_applied": True,
                "orientation_fallback_mode": "auto_min_z_span",
                "orientation_fallback_reason": failure_message,
            }
        )
        return placed, target, lipid_distance, placement_report
    raise ValueError(failure_message)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Build a CHARMM36 head-to-tail cyclic peptide/DPPG membrane "
            "system from a CHARMM-GUI membrane template."
        )
    )
    parser.add_argument("--template", default="memb_gromacs")
    parser.add_argument(
        "--mdp-source",
        default=None,
        help=(
            "Directory containing step6.0_minimization.mdp, step6.*_equilibration.mdp, "
            "and step7_production.mdp. Defaults to --template."
        ),
    )
    parser.add_argument("--peptide", required=True)
    parser.add_argument("--output")
    parser.add_argument("--gmx", default="gmx_mpi")
    parser.add_argument("--forcefield", default="charmm36-jul2022")
    parser.add_argument(
        "--forcefield-dir",
        help="Absolute path to a complete CHARMM36 .ff directory.",
    )
    parser.add_argument(
        "--peptide-posres-profile",
        choices=("default", "article_equal"),
        default="default",
        help=(
            "Schedule used to inject peptide heavy-atom restraint macros into "
            "step6.* MDP files."
        ),
    )
    parser.add_argument(
        "--max-terminal-distance-a",
        type=float,
        default=2.20,
        help=(
            "Maximum accepted last-C to first-N distance in Angstrom. It must also "
            "remain below the GROMACS cyclic-detection limit of 2.50 A."
        ),
    )
    parser.add_argument("--z-offset", type=float, default=2.50)
    parser.add_argument(
        "--rotation-x",
        type=float,
        default=None,
        help="Manual X rotation in degrees. Setting X or Y disables automatic orientation.",
    )
    parser.add_argument(
        "--rotation-y",
        type=float,
        default=None,
        help="Manual Y rotation in degrees. Setting X or Y disables automatic orientation.",
    )
    parser.add_argument("--rotation-z", type=float, default=0.0)
    parser.add_argument(
        "--auto-orient-step",
        type=float,
        default=30.0,
        help="Angular grid step in degrees for automatic X/Y orientation search.",
    )
    parser.add_argument(
        "--auto-orient-candidates",
        type=int,
        default=12,
        help="Number of lowest-Z-span orientations tested against the membrane.",
    )
    parser.add_argument(
        "--orientation-mode",
        choices=[
            "auto_min_z_span",
            "principal_plane_parallel",
            "principal_axis_parallel",
        ],
        default="principal_plane_parallel",
        help=(
            "auto_min_z_span keeps the previous grid search. "
            "principal_plane_parallel rotates the peptide best-fit PCA plane "
            "parallel to the membrane XY plane. principal_axis_parallel rotates "
            "the longest PCA axis into the membrane XY plane."
        ),
    )
    parser.add_argument(
        "--auto-min-z-fallback",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "If the requested PCA orientation cannot fit above the membrane at the "
            "fixed surface distance, search lower-Z-span orientations while keeping "
            "the membrane distance and face-direction rules unchanged."
        ),
    )
    parser.add_argument("--overlap-cutoff", type=float, default=0.22)
    parser.add_argument("--min-lipid-distance", type=float, default=0.20)
    parser.add_argument(
        "--box-margin-nm",
        type=float,
        default=0.15,
        help=(
            "Minimum Cartesian clearance between peptide atoms and a box edge. "
            "This is a coordinate-placement guard, not a peptide-membrane distance."
        ),
    )
    parser.add_argument("--auto-shift-step", type=float, default=0.05)
    parser.add_argument(
        "--placement-mode",
        choices=["com_offset", "com_to_upper_p", "lowest_atom_to_upper_p"],
        default="com_to_upper_p",
        help=(
            "com_offset places the peptide COM at membrane_center_z + z_offset. "
            "com_to_upper_p places the peptide COM at upper_leaflet_phosphorus_z + "
            "z_offset. "
            "lowest_atom_to_upper_p fixes the lowest peptide atom above the upper "
            "leaflet phosphorus plane."
        ),
    )
    parser.add_argument(
        "--lowest-atom-surface-distance",
        type=float,
        default=None,
        help=(
            "Distance in nm from peptide lowest atom to the upper leaflet phosphorus "
            "plane when --placement-mode lowest_atom_to_upper_p is used. Defaults to "
            "--z-offset if omitted."
        ),
    )
    parser.add_argument(
        "--charge-face-to-membrane",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "After orienting the peptide parallel to the membrane, flip it if needed "
            "so the Lys/Arg-rich positive face points toward the membrane."
        ),
    )
    parser.add_argument(
        "--hydrophobic-face-to-membrane",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "After orienting the peptide parallel to the membrane, flip it if needed "
            "so the hydrophobic sidechain-rich face points toward the membrane and "
            "the more hydrophilic face points toward water."
        ),
    )
    parser.add_argument("--skip-genion", action="store_true")
    parser.add_argument(
        "--check-pdb-only",
        action="store_true",
        help="Validate head-to-tail PDB geometry without requiring GROMACS or a force field.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    template = Path(args.template).resolve()
    mdp_source = Path(args.mdp_source).resolve() if args.mdp_source else template
    peptide_pdb = Path(args.peptide).resolve()

    if not 0.50 < args.max_terminal_distance_a < 2.50:
        raise ValueError("--max-terminal-distance-a must be between 0.50 and 2.50 A.")
    if not 0.0 < args.auto_orient_step <= 90.0:
        raise ValueError("--auto-orient-step must be in (0, 90].")
    if args.auto_orient_candidates < 1:
        raise ValueError("--auto-orient-candidates must be at least 1.")
    if not 0.0 <= args.box_margin_nm < 0.5:
        raise ValueError("--box-margin-nm must be in [0, 0.5) nm.")
    if not peptide_pdb.exists():
        raise FileNotFoundError(peptide_pdb)
    if args.check_pdb_only:
        with tempfile.TemporaryDirectory() as temporary:
            report = prepare_headtail_pdb(
                peptide_pdb,
                Path(temporary) / "peptide_headtail_input.pdb",
                args.max_terminal_distance_a,
            )
        print(json.dumps(report, indent=2))
        return
    if not args.output:
        raise ValueError("--output is required unless --check-pdb-only is used.")

    output = Path(args.output).resolve()
    forcefield_dir, forcefield_name, searched_roots = resolve_forcefield_dir(
        args.gmx, args.forcefield, args.forcefield_dir
    )
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}")
    output.mkdir(parents=True, exist_ok=True)

    required = [
        template / "step5_input.gro",
        template / "toppar",
        mdp_source / "step6.0_minimization.mdp",
        mdp_source / "step7_production.mdp",
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Missing template files: {missing}")
    equilibration_mdps = sorted(mdp_source.glob("step6.*_equilibration.mdp"))
    if not equilibration_mdps:
        raise FileNotFoundError(
            f"No step6.*_equilibration.mdp files found in MDP source: {mdp_source}"
        )
    report = {
        "topology": "head_to_tail_backbone_cyclization",
        "template": str(template),
        "mdp_source": str(mdp_source),
        "equilibration_mdp_count": len(equilibration_mdps),
        "peptide_pdb": str(peptide_pdb),
        "gmx": args.gmx,
        "requested_forcefield": args.forcefield,
        "forcefield": forcefield_name,
        "forcefield_source": str(forcefield_dir),
        "forcefield_search_roots": [str(path) for path in searched_roots],
        "peptide_posres_profile": args.peptide_posres_profile,
        "gromacs_ring_detection_distance_A": [0.50, 2.50],
        "configured_max_terminal_distance_A": args.max_terminal_distance_a,
        "z_offset_nm": args.z_offset,
        "requested_rotation_x_deg": args.rotation_x,
        "requested_rotation_y_deg": args.rotation_y,
        "rotation_z_deg": args.rotation_z,
        "requested_orientation_mode": args.orientation_mode,
        "requested_auto_min_z_fallback": args.auto_min_z_fallback,
        "requested_charge_face_to_membrane": args.charge_face_to_membrane,
        "requested_hydrophobic_face_to_membrane": args.hydrophobic_face_to_membrane,
        "overlap_cutoff_nm": args.overlap_cutoff,
        "special_bond_detection": (
            "disabled with local empty specbond.dat; this builder creates a pure "
            "head-to-tail topology and does not add disulfides"
        ),
    }

    local_forcefield = output / forcefield_dir.name
    shutil.copytree(forcefield_dir, local_forcefield)
    shutil.copytree(template / "toppar", output / "toppar")
    for source in [
        mdp_source / "step6.0_minimization.mdp",
        *equilibration_mdps,
        mdp_source / "step7_production.mdp",
    ]:
        adapt_mdp(source, output / source.name)
    shutil.copy2(Path(__file__).with_name("ions.mdp"), output / "ions.mdp")
    shutil.copy2(
        Path(__file__).with_name("run_md_dppg_200ns.sh"),
        output / "run_md_dppg_200ns.sh",
    )

    peptide_work = output / "peptide_topology"
    peptide_work.mkdir()
    (peptide_work / local_forcefield.name).symlink_to(
        Path("..") / local_forcefield.name
    )
    # Prevent close cysteines from being converted into an unintended disulfide.
    (peptide_work / "specbond.dat").write_text("0\n")
    prepared_pdb = peptide_work / "peptide_headtail_input.pdb"
    report["headtail_pdb_preparation"] = prepare_headtail_pdb(
        peptide_pdb,
        prepared_pdb,
        args.max_terminal_distance_a,
    )

    peptide_top = peptide_work / "peptide_generated.top"
    run(
        [
            args.gmx,
            "pdb2gmx",
            "-f",
            prepared_pdb.name,
            "-o",
            "peptide.gro",
            "-p",
            peptide_top.name,
            "-i",
            "posre_peptide.itp",
            "-ff",
            forcefield_name,
            "-water",
            "tip3p",
            "-ignh",
            "-noss",
            "-cmap",
            "-chainsep",
            "id_or_ter",
            "-merge",
            "no",
        ],
        cwd=peptide_work,
        log_name="pdb2gmx.log",
    )
    peptide_itp, peptide_molecule = copy_peptide_itps(
        peptide_work, output, peptide_top
    )
    report["peptide_position_restraints"] = apply_peptide_posres_macros(
        peptide_itp, output
    )
    report["peptide_position_restraint_relaxation"] = (
        apply_peptide_posres_relaxation_to_mdps(
            output,
            report["peptide_position_restraints"]["enabled"],
            args.peptide_posres_profile,
        )
    )
    report["peptide_moleculetype"] = peptide_molecule
    report["headtail_topology"] = verify_headtail_topology(peptide_itp)

    _, membrane_atoms, box = read_gro(template / "step5_input.gro")
    _, peptide_atoms, _ = read_gro(peptide_work / "peptide.gro")
    center_z = membrane_center_z(membrane_atoms)
    lipid_atoms = [atom for atom in membrane_atoms if atom.resname in LIPIDS]
    requested_offset = args.z_offset
    peptide_atoms, target, lipid_distance, placement_report = find_peptide_placement(
        peptide_atoms,
        lipid_atoms,
        box,
        center_z,
        requested_offset,
        args.rotation_z,
        args.rotation_x,
        args.rotation_y,
        args.auto_orient_step,
        args.auto_orient_candidates,
        args.min_lipid_distance,
        args.auto_shift_step,
        args.placement_mode,
        args.lowest_atom_surface_distance,
        args.orientation_mode,
        args.charge_face_to_membrane,
        args.hydrophobic_face_to_membrane,
        args.box_margin_nm,
        args.auto_min_z_fallback,
    )

    kept_membrane, removed = remove_overlapping_solvent(
        membrane_atoms, peptide_atoms, box, args.overlap_cutoff
    )
    combined_atoms, peptide_atom_count = renumber_and_append(
        kept_membrane, peptide_atoms
    )
    preion_gro = output / "system_preion.gro"
    write_gro(
        preion_gro,
        "DPPG membrane plus head-to-tail cyclic peptide before neutralization",
        combined_atoms,
        box,
    )
    counts = count_molecules(kept_membrane)
    write_headtail_topology(
        output / "topol.top", forcefield_name, counts, peptide_molecule
    )
    write_index(output / "index_preion.ndx", preion_gro, peptide_atom_count)

    report["membrane_center_z_nm"] = center_z
    report["peptide_target_nm"] = target
    report["requested_z_offset_nm"] = requested_offset
    report["actual_z_offset_nm"] = target[2] - center_z
    report["placement"] = placement_report
    report["peptide_lipid_min_distance_nm"] = lipid_distance
    report["box_boundary_margin_nm"] = args.box_margin_nm
    report["removed_overlapping_residues"] = dict(removed)
    report["preion_molecule_counts"] = dict(counts)
    report["peptide_atom_count"] = peptide_atom_count

    final_gro = output / "system_ions.gro"
    if args.skip_genion:
        shutil.copy2(preion_gro, final_gro)
        shutil.copy2(output / "index_preion.ndx", output / "index.ndx")
        report["genion_skipped"] = True
    else:
        run(
            [
                args.gmx,
                "grompp",
                "-f",
                "ions.mdp",
                "-c",
                preion_gro.name,
                "-r",
                preion_gro.name,
                "-p",
                "topol.top",
                "-n",
                "index_preion.ndx",
                "-o",
                "ions.tpr",
                "-maxwarn",
                "1",
            ],
            cwd=output,
            log_name="grompp_ions.log",
        )
        run(
            [
                args.gmx,
                "genion",
                "-s",
                "ions.tpr",
                "-o",
                final_gro.name,
                "-p",
                "topol.top",
                "-n",
                "index_preion.ndx",
                "-pname",
                "POT",
                "-nname",
                "CLA",
                "-neutral",
            ],
            cwd=output,
            stdin="TIP3\n",
            log_name="genion.log",
        )
        write_index(output / "index.ndx", final_gro, peptide_atom_count)
        report["genion_skipped"] = False

    run(
        [
            args.gmx,
            "grompp",
            "-f",
            "step6.0_minimization.mdp",
            "-c",
            final_gro.name,
            "-r",
            final_gro.name,
            "-p",
            "topol.top",
            "-n",
            "index.ndx",
            "-o",
            "step6.0_minimization.tpr",
        ],
        cwd=output,
        log_name="grompp_minimization.log",
    )
    (output / "build_report.json").write_text(json.dumps(report, indent=2))
    print(f"\nBuild completed: {output}")
    print("Next command:")
    print(f"  cd {output} && GMX={args.gmx} bash run_md_dppg_200ns.sh")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

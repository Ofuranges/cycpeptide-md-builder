#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


LIPIDS = {"POPE", "POPG"}
SOLVENT = {"TIP3", "POT", "CLA"}


@dataclass
class GroAtom:
    resid: int
    resname: str
    atomname: str
    atomnr: int
    x: float
    y: float
    z: float


def run(command: list[str], cwd: Path, stdin: str | None = None, log_name: str | None = None) -> None:
    print("+", " ".join(command))
    result = subprocess.run(
        command,
        cwd=cwd,
        input=stdin,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if log_name:
        (cwd / log_name).write_text(result.stdout)
    if result.returncode:
        print(result.stdout)
        raise RuntimeError(f"Command failed with exit code {result.returncode}: {' '.join(command)}")


def gromacs_data_prefix(gmx: str) -> Path | None:
    try:
        result = subprocess.run(
            [gmx, "--version"],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
        )
    except FileNotFoundError:
        return None
    match = re.search(r"(?m)^\s*Data prefix:\s*(.+?)\s*$", result.stdout)
    return Path(match.group(1)).expanduser().resolve() if match else None


def resolve_forcefield_dir(
    gmx: str,
    forcefield: str,
    explicit_dir: str | None,
) -> tuple[Path, str, list[Path]]:
    requested_name = forcefield[:-3] if forcefield.endswith(".ff") else forcefield
    directory_name = f"{requested_name}.ff"
    search_roots: list[Path] = []

    if explicit_dir:
        explicit = Path(explicit_dir).expanduser().resolve()
        if explicit.name.endswith(".ff"):
            candidates = [explicit]
        else:
            candidates = [explicit / directory_name]
    else:
        candidates = []
        search_roots.append(Path.cwd())
        gmxlibrary = os.environ.get("GMXLIB")
        if gmxlibrary:
            search_roots.extend(
                Path(item).expanduser().resolve()
                for item in gmxlibrary.split(os.pathsep)
                if item
            )
        data_prefix = gromacs_data_prefix(gmx)
        if data_prefix:
            search_roots.extend(
                [
                    data_prefix / "share" / "memb_gromacs" / "top",
                    data_prefix / "share" / "top",
                    data_prefix / "top",
                ]
            )
        candidates.extend(root / directory_name for root in search_roots)

    for candidate in candidates:
        if not candidate.is_dir():
            continue
        required = [
            candidate / "forcefield.itp",
            candidate / "aminoacids.rtp",
        ]
        missing = [path.name for path in required if not path.exists()]
        if missing:
            raise FileNotFoundError(
                f"Force-field directory {candidate} is incomplete; missing {missing}."
            )
        resolved_name = candidate.name[:-3]
        return candidate, resolved_name, search_roots

    available = []
    for root in search_roots:
        if root.is_dir():
            available.extend(sorted(path for path in root.glob("*.ff") if path.is_dir()))
    available_text = "\n".join(f"  - {path}" for path in available) or "  (none found)"
    raise FileNotFoundError(
        f"Could not find complete force field {directory_name}.\n"
        f"Available force fields in searched locations:\n{available_text}\n"
        "Install/copy a complete CHARMM36 .ff directory, then pass "
        "--forcefield-dir /absolute/path/to/charmm36-xxx.ff."
    )


def resolve_specbond_file(
    gmx: str,
    forcefield_dir: Path,
    explicit_file: str | None,
) -> tuple[Path, list[Path]]:
    candidates: list[Path] = []
    if explicit_file:
        candidates.append(Path(explicit_file).expanduser().resolve())
    candidates.append(forcefield_dir / "specbond.dat")
    candidates.append(Path.cwd() / "specbond.dat")
    data_prefix = gromacs_data_prefix(gmx)
    if data_prefix:
        candidates.extend(
            [
                data_prefix / "share" / "memb_gromacs" / "top" / "specbond.dat",
                data_prefix / "share" / "top" / "specbond.dat",
                data_prefix / "top" / "specbond.dat",
            ]
        )
    for candidate in candidates:
        if candidate.is_file():
            text = candidate.read_text(errors="replace")
            if re.search(r"(?m)^\s*CYS\s+SG\s+\d+\s+CYS\s+SG\s+\d+", text):
                return candidate, candidates
            raise ValueError(
                f"Found {candidate}, but it contains no CYS-SG/CYS-SG special-bond rule."
            )
    searched = "\n".join(f"  - {path}" for path in candidates)
    raise FileNotFoundError(
        "Could not find a usable global specbond.dat.\n"
        f"Searched:\n{searched}\n"
        "Pass --specbond-file /absolute/path/to/specbond.dat."
    )


def read_gro(path: Path) -> tuple[str, list[GroAtom], tuple[float, float, float]]:
    lines = path.read_text().splitlines()
    if len(lines) < 3:
        raise ValueError(f"Invalid GRO file: {path}")
    n_atoms = int(lines[1].strip())
    atom_lines = lines[2 : 2 + n_atoms]
    if len(atom_lines) != n_atoms:
        raise ValueError(f"Truncated GRO file: {path}")
    atoms = []
    for line in atom_lines:
        atoms.append(
            GroAtom(
                resid=int(line[0:5]),
                resname=line[5:10].strip(),
                atomname=line[10:15].strip(),
                atomnr=int(line[15:20]),
                x=float(line[20:28]),
                y=float(line[28:36]),
                z=float(line[36:44]),
            )
        )
    box_values = [float(value) for value in lines[2 + n_atoms].split()]
    if len(box_values) < 3 or any(value <= 0 for value in box_values[:3]):
        raise ValueError("Only positive orthorhombic boxes are supported.")
    return lines[0], atoms, tuple(box_values[:3])


def write_gro(path: Path, title: str, atoms: list[GroAtom], box: tuple[float, float, float]) -> None:
    lines = [title, str(len(atoms))]
    for atom_number, atom in enumerate(atoms, start=1):
        lines.append(
            f"{atom.resid % 100000:5d}{atom.resname:<5.5s}{atom.atomname:>5.5s}"
            f"{atom_number % 100000:5d}{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}"
        )
    lines.append(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}")
    path.write_text("\n".join(lines) + "\n")


def residue_blocks(atoms: list[GroAtom]) -> list[list[GroAtom]]:
    blocks: list[list[GroAtom]] = []
    previous = None
    for atom in atoms:
        key = (atom.resid, atom.resname)
        if key != previous:
            blocks.append([])
            previous = key
        blocks[-1].append(atom)
    return blocks


def pbc_delta(value: float, box_length: float) -> float:
    return value - box_length * round(value / box_length)


def distance_pbc(a: GroAtom, b: GroAtom, box: tuple[float, float, float]) -> float:
    dx = pbc_delta(a.x - b.x, box[0])
    dy = pbc_delta(a.y - b.y, box[1])
    dz = pbc_delta(a.z - b.z, box[2])
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def validate_input_pdb(path: Path) -> dict:
    residues = []
    sulfur_atoms = []
    previous = None
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom_name = line[12:16].strip()
        residue_name = line[17:20].strip()
        chain = line[21:22]
        residue_number = int(line[22:26])
        key = (chain, residue_number, residue_name)
        if key != previous:
            residues.append(key)
            previous = key
        if atom_name == "SG":
            sulfur_atoms.append(
                (
                    key,
                    (
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    ),
                )
            )
    if len(residues) < 2:
        raise ValueError("Peptide PDB contains fewer than two residues.")
    if residues[0][2] != "CYS" or residues[-1][2] != "CYS":
        raise ValueError("The first and last residues must both be named CYS.")
    terminal_sulfurs = [
        item for item in sulfur_atoms if item[0] in {residues[0], residues[-1]}
    ]
    if len(terminal_sulfurs) != 2:
        raise ValueError("Could not find exactly two terminal CYS SG atoms.")
    sg_distance = math.dist(terminal_sulfurs[0][1], terminal_sulfurs[1][1])
    if not 1.8 <= sg_distance <= 2.6:
        raise ValueError(
            f"Terminal SG-SG distance is {sg_distance:.3f} A; expected about 2.0-2.3 A."
        )
    return {
        "residue_count": len(residues),
        "first_residue": residues[0],
        "last_residue": residues[-1],
        "terminal_sg_distance_A": sg_distance,
    }


def prepare_disulfide_pdb(source: Path, target: Path, target_distance_A: float = 2.05) -> dict:
    lines = source.read_text().splitlines()
    residues = []
    previous = None
    atom_records = []
    for index, line in enumerate(lines):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        key = (line[21:22], int(line[22:26]), line[17:20].strip())
        if key != previous:
            residues.append(key)
            previous = key
        atom_records.append((index, key, line[12:16].strip()))
    terminal_keys = {residues[0], residues[-1]}
    terminal_sg = [
        (index, key)
        for index, key, atom_name in atom_records
        if key in terminal_keys and atom_name == "SG"
    ]
    if len(terminal_sg) != 2:
        raise ValueError("Could not identify two terminal SG records for disulfide preparation.")

    coords = []
    for index, _key in terminal_sg:
        line = lines[index]
        coords.append(
            [
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            ]
        )
    original_distance = math.dist(coords[0], coords[1])
    adjusted = not 1.95 <= original_distance <= 2.15
    if adjusted:
        midpoint = [(coords[0][i] + coords[1][i]) / 2.0 for i in range(3)]
        vector = [coords[1][i] - coords[0][i] for i in range(3)]
        length = math.sqrt(sum(value * value for value in vector))
        unit = [value / length for value in vector]
        half = target_distance_A / 2.0
        coords = [
            [midpoint[i] - unit[i] * half for i in range(3)],
            [midpoint[i] + unit[i] * half for i in range(3)],
        ]
        for (line_index, _key), xyz in zip(terminal_sg, coords):
            line = lines[line_index]
            lines[line_index] = (
                line[:30]
                + f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}"
                + line[54:]
            )
    target.write_text("\n".join(lines) + "\n")
    return {
        "original_sg_distance_A": original_distance,
        "pdb2gmx_input_sg_distance_A": math.dist(coords[0], coords[1]),
        "sg_coordinates_adjusted": adjusted,
    }


def parse_moleculetype(itp_path: Path) -> str:
    section = None
    for raw in itp_path.read_text().splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            section = line.strip("[] ").lower()
            continue
        if section == "moleculetype":
            return line.split()[0]
    raise ValueError(f"No [ moleculetype ] found in {itp_path}")


def section_name(line: str) -> str | None:
    match = re.match(r"^\s*\[\s*([^\]]+?)\s*\]", line)
    return match.group(1).strip().lower() if match else None


def extract_peptide_itp_from_top(peptide_top: Path, peptide_itp: Path) -> bool:
    lines = peptide_top.read_text().splitlines()
    molecule_start = None
    system_start = None
    for index, line in enumerate(lines):
        section = section_name(line)
        if section == "moleculetype" and molecule_start is None:
            molecule_start = index
        elif section == "system" and molecule_start is not None:
            system_start = index
            break
    if molecule_start is None:
        return False
    if system_start is None:
        system_start = len(lines)

    extracted = []
    for line in lines[molecule_start:system_start]:
        include = re.match(r'\s*#include\s+"([^"]+)"', line)
        if include and "posre" not in Path(include.group(1)).name.lower():
            # Force-field, water, and ion includes belong to the final system topology,
            # not to the peptide moleculetype.
            continue
        extracted.append(line)
    peptide_itp.write_text("\n".join(extracted).rstrip() + "\n")
    parse_moleculetype(peptide_itp)
    return True


def verify_disulfide(itp_path: Path) -> dict:
    section = None
    sg_by_residue = {}
    bonds = set()
    residues = set()
    for raw in itp_path.read_text().splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("["):
            section = line.strip("[] ").lower()
            continue
        fields = line.split()
        if section == "atoms" and len(fields) >= 5:
            atom_id = int(fields[0])
            residue_number = int(fields[2])
            residue_name = fields[3]
            atom_name = fields[4]
            residues.add(residue_number)
            if atom_name == "SG" and residue_name.upper().startswith("CYS"):
                sg_by_residue[residue_number] = atom_id
        elif section == "bonds" and len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
            bonds.add(tuple(sorted((int(fields[0]), int(fields[1])))))
    if len(sg_by_residue) < 2:
        raise ValueError("Generated peptide topology does not contain two cysteine SG atoms.")
    first_residue = min(residues)
    last_residue = max(residues)
    if first_residue not in sg_by_residue or last_residue not in sg_by_residue:
        raise ValueError("Terminal residues in the generated topology are not disulfide cysteines.")
    sg_pair = tuple(sorted((sg_by_residue[first_residue], sg_by_residue[last_residue])))
    if sg_pair not in bonds:
        raise ValueError(
            "No terminal SG-SG bond was found in peptide.itp. "
            "Check SG distance and the selected CHARMM36 specbond.dat."
        )
    return {
        "first_sg_atom": sg_pair[0],
        "last_sg_atom": sg_pair[1],
        "sg_sg_bond_present": True,
    }


def copy_peptide_itps(peptide_work: Path, output_dir: Path, peptide_top: Path) -> tuple[Path, str]:
    peptide_itp = output_dir / "peptide.itp"
    if extract_peptide_itp_from_top(peptide_top, peptide_itp):
        for source in peptide_work.glob("*.itp"):
            if "posre" in source.name.lower():
                shutil.copy2(source, output_dir / source.name)
        return peptide_itp, parse_moleculetype(peptide_itp)

    local_includes = []
    for raw in peptide_top.read_text().splitlines():
        match = re.match(r'\s*#include\s+"([^"]+)"', raw)
        if not match:
            continue
        include = match.group(1)
        include_path = peptide_work / include
        if include_path.exists() and include_path.suffix == ".itp":
            local_includes.append(include_path)
    if not local_includes:
        candidates = [
            path
            for path in peptide_work.glob("*.itp")
            if "posre" not in path.name.lower()
        ]
        local_includes = candidates
    molecule_itps = []
    for path in local_includes:
        try:
            molecule_name = parse_moleculetype(path)
            if molecule_name.upper() not in {
                "SOL",
                "TIP3",
                "TIP3P",
                "WATER",
                "NA",
                "CL",
                "POT",
                "CLA",
                "ION",
            }:
                molecule_itps.append(path)
        except ValueError:
            pass
    if len(molecule_itps) != 1:
        raise ValueError(
            f"Expected one peptide moleculetype ITP, found: {[p.name for p in molecule_itps]}"
        )
    text = molecule_itps[0].read_text()
    for source in peptide_work.glob("*.itp"):
        if source == molecule_itps[0]:
            continue
        if "posre" in source.name.lower():
            target = output_dir / source.name
            shutil.copy2(source, target)
    peptide_itp.write_text(text)
    return peptide_itp, parse_moleculetype(peptide_itp)


def membrane_center_z(atoms: list[GroAtom]) -> float:
    phosphorus = [
        atom.z
        for atom in atoms
        if atom.resname in LIPIDS and atom.atomname == "P"
    ]
    if not phosphorus:
        lipid_z = [atom.z for atom in atoms if atom.resname in LIPIDS]
        if not lipid_z:
            raise ValueError("No POPE/POPG atoms found in membrane template.")
        return sum(lipid_z) / len(lipid_z)
    return sum(phosphorus) / len(phosphorus)


def membrane_upper_surface_z(atoms: list[GroAtom]) -> float:
    center_z = membrane_center_z(atoms)
    phosphorus = [
        atom.z
        for atom in atoms
        if atom.resname in LIPIDS and atom.atomname == "P" and atom.z >= center_z
    ]
    if phosphorus:
        return sum(phosphorus) / len(phosphorus)
    lipid_z = [atom.z for atom in atoms if atom.resname in LIPIDS and atom.z >= center_z]
    if not lipid_z:
        raise ValueError("No upper-leaflet POPE/POPG atoms found in membrane template.")
    return sum(lipid_z) / len(lipid_z)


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
        x0, y0, z0 = atom.x - center[0], atom.y - center[1], atom.z - center[2]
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
            GroAtom(atom.resid, atom.resname, atom.atomname, atom.atomnr, x3, y3, z3)
        )
    return rotated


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
    membrane_surface_z: float,
    requested_offset: float,
    rotation_z: float,
    rotation_x: float | None,
    rotation_y: float | None,
    orientation_mode: str,
    auto_orient_step: float,
    auto_orient_candidates: int,
    placement_mode: str,
    lowest_atom_surface_distance: float,
    min_lipid_distance: float,
    shift_step: float,
) -> tuple[list[GroAtom], tuple[float, float, float], float, dict]:
    margin = 0.15
    if rotation_x is not None or rotation_y is not None or orientation_mode == "manual":
        orientation_angles = [(rotation_x or 0.0, rotation_y or 0.0)]
        orientation_label = "manual"
    elif orientation_mode in {"auto", "parallel_surface"}:
        orientation_angles = orientation_grid(auto_orient_step)
        orientation_label = orientation_mode
    else:
        orientation_angles = [(0.0, 0.0)]
        orientation_label = "original"

    orientations = []
    for candidate_x, candidate_y in orientation_angles:
        rotated = rotate_peptide(peptide_atoms, candidate_x, candidate_y, rotation_z)
        extents = coordinate_extents(rotated)
        if (
            box[0] / 2.0 + extents["min_x"] < margin
            or box[0] / 2.0 + extents["max_x"] > box[0] - margin
            or box[1] / 2.0 + extents["min_y"] < margin
            or box[1] / 2.0 + extents["max_y"] > box[1] - margin
            or extents["span_z"] > box[2] - 2.0 * margin
        ):
            continue
        orientations.append((extents["span_z"], candidate_x, candidate_y, rotated, extents))

    if not orientations:
        raise ValueError("No tested peptide orientation fits inside the simulation box.")
    orientations.sort(key=lambda item: item[0])
    if orientation_label in {"auto", "parallel_surface"}:
        orientations = orientations[:auto_orient_candidates]

    attempted = []
    for _, candidate_x, candidate_y, rotated, extents in orientations:
        if placement_mode == "lowest_atom_to_upper_surface":
            requested_target_z = membrane_surface_z + lowest_atom_surface_distance - extents["min_z"]
        else:
            requested_target_z = membrane_z + requested_offset
        minimum_target_z = margin - extents["min_z"]
        maximum_target_z = box[2] - margin - extents["max_z"]
        target_z = min(requested_target_z, maximum_target_z)
        target_z = max(target_z, minimum_target_z)
        initial_target_z = target_z
        best_distance = -1.0
        while target_z <= maximum_target_z + 1e-9:
            target = (box[0] / 2.0, box[1] / 2.0, target_z)
            placed = translate_peptide(rotated, target)
            lipid_distance = minimum_distance(placed, lipid_atoms, box)
            best_distance = max(best_distance, lipid_distance)
            if lipid_distance >= min_lipid_distance:
                return placed, target, lipid_distance, {
                    "mode": orientation_label,
                    "placement_mode": placement_mode,
                    "rotation_x_deg": candidate_x,
                    "rotation_y_deg": candidate_y,
                    "rotation_z_deg": rotation_z,
                    "oriented_span_x_nm": extents["span_x"],
                    "oriented_span_y_nm": extents["span_y"],
                    "oriented_span_z_nm": extents["span_z"],
                    "membrane_upper_surface_z_nm": membrane_surface_z,
                    "requested_lowest_atom_surface_distance_nm": lowest_atom_surface_distance,
                    "actual_lowest_atom_surface_distance_nm": target_z + extents["min_z"] - membrane_surface_z,
                    "requested_target_z_nm": requested_target_z,
                    "selected_target_z_nm": target_z,
                    "initial_target_z_nm": initial_target_z,
                    "initial_target_z_clamped_to_box": abs(initial_target_z - requested_target_z) > 1e-8,
                    "additional_upward_shift_nm": target_z - initial_target_z,
                    "tested_orientation_count": len(orientations),
                    "attempted_orientations_before_success": len(attempted),
                }
            target_z += shift_step
        attempted.append(
            {
                "rotation_x_deg": candidate_x,
                "rotation_y_deg": candidate_y,
                "span_z_nm": extents["span_z"],
                "best_lipid_distance_nm": best_distance,
            }
        )

    raise ValueError(
        "Could not find a peptide orientation and Z position that fit inside the box "
        f"with lipid distance >= {min_lipid_distance:.3f} nm. Tested orientations: {attempted}"
    )


def remove_overlapping_solvent(
    membrane_atoms: list[GroAtom],
    peptide_atoms: list[GroAtom],
    box: tuple[float, float, float],
    cutoff: float,
) -> tuple[list[GroAtom], Counter]:
    kept = []
    removed = Counter()
    cutoff_sq = cutoff * cutoff
    for block in residue_blocks(membrane_atoms):
        residue_name = block[0].resname
        if residue_name not in SOLVENT:
            kept.extend(block)
            continue
        overlap = False
        for solvent_atom in block:
            for peptide_atom in peptide_atoms:
                dx = pbc_delta(solvent_atom.x - peptide_atom.x, box[0])
                dy = pbc_delta(solvent_atom.y - peptide_atom.y, box[1])
                dz = pbc_delta(solvent_atom.z - peptide_atom.z, box[2])
                if dx * dx + dy * dy + dz * dz < cutoff_sq:
                    overlap = True
                    break
            if overlap:
                break
        if overlap:
            removed[residue_name] += 1
        else:
            kept.extend(block)
    return kept, removed


def minimum_distance(
    first: list[GroAtom],
    second: list[GroAtom],
    box: tuple[float, float, float],
    cell_size: float = 0.50,
) -> float:
    n_cells = tuple(max(1, int(length / cell_size)) for length in box)
    cells: dict[tuple[int, int, int], list[GroAtom]] = defaultdict(list)
    for atom in second:
        key = (
            int(atom.x / box[0] * n_cells[0]) % n_cells[0],
            int(atom.y / box[1] * n_cells[1]) % n_cells[1],
            int(atom.z / box[2] * n_cells[2]) % n_cells[2],
        )
        cells[key].append(atom)
    minimum = float("inf")
    for atom_a in first:
        center = (
            int(atom_a.x / box[0] * n_cells[0]) % n_cells[0],
            int(atom_a.y / box[1] * n_cells[1]) % n_cells[1],
            int(atom_a.z / box[2] * n_cells[2]) % n_cells[2],
        )
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    key = (
                        (center[0] + dx) % n_cells[0],
                        (center[1] + dy) % n_cells[1],
                        (center[2] + dz) % n_cells[2],
                    )
                    for atom_b in cells.get(key, []):
                        minimum = min(minimum, distance_pbc(atom_a, atom_b, box))
    return minimum


def renumber_and_append(
    membrane_atoms: list[GroAtom], peptide_atoms: list[GroAtom]
) -> tuple[list[GroAtom], int]:
    max_residue = max(atom.resid for atom in membrane_atoms)
    peptide_residue_order = []
    previous = None
    for atom in peptide_atoms:
        if atom.resid != previous:
            peptide_residue_order.append(atom.resid)
            previous = atom.resid
    residue_map = {
        residue: max_residue + index + 1
        for index, residue in enumerate(peptide_residue_order)
    }
    appended = [
        GroAtom(
            residue_map[atom.resid],
            atom.resname,
            atom.atomname,
            0,
            atom.x,
            atom.y,
            atom.z,
        )
        for atom in peptide_atoms
    ]
    return membrane_atoms + appended, len(appended)


def count_molecules(atoms: list[GroAtom]) -> Counter:
    return Counter(block[0].resname for block in residue_blocks(atoms))


def write_topology(
    path: Path,
    forcefield: str,
    molecule_counts: Counter,
    peptide_molecule: str,
) -> None:
    lines = [
        "; Automatically assembled from a CHARMM-GUI POPE:POPG template",
        f'#include "{forcefield}.ff/forcefield.itp"',
        '#include "toppar/POPG.itp"',
        '#include "toppar/POPE.itp"',
        '#include "toppar/POT.itp"',
        '#include "toppar/CLA.itp"',
        '#include "toppar/TIP3.itp"',
        '#include "peptide.itp"',
        "",
        "[ system ]",
        "POPE:POPG 3:1 membrane with disulfide-cyclized peptide",
        "",
        "[ molecules ]",
        "; Compound        #mols",
    ]
    for molecule in ("POPG", "POPE", "POT", "CLA", "TIP3"):
        lines.append(f"{molecule:<18s}{molecule_counts.get(molecule, 0)}")
    lines.append(f"{peptide_molecule:<18s}1")
    path.write_text("\n".join(lines) + "\n")


def write_index(path: Path, gro_path: Path, peptide_atom_count: int) -> None:
    _, atoms, _ = read_gro(gro_path)
    total = len(atoms)
    peptide_start = total - peptide_atom_count + 1
    groups = {
        "SOLU": list(range(peptide_start, total + 1)),
        "MEMB": [],
        "POPG": [],
        "POPE": [],
        "SOLV": [],
        "TIP3": [],
        "IONS": [],
        "SOLU_MEMB": [],
        "SYSTEM": list(range(1, total + 1)),
    }
    for index, atom in enumerate(atoms, start=1):
        if index >= peptide_start:
            continue
        if atom.resname in LIPIDS:
            groups["MEMB"].append(index)
            groups[atom.resname].append(index)
        elif atom.resname in SOLVENT:
            groups["SOLV"].append(index)
            if atom.resname == "TIP3":
                groups["TIP3"].append(index)
            else:
                groups["IONS"].append(index)
    groups["SOLU_MEMB"] = groups["SOLU"] + groups["MEMB"]
    lines = []
    for name, indices in groups.items():
        lines.append(f"[ {name} ]")
        for start in range(0, len(indices), 15):
            lines.append(" ".join(f"{value:6d}" for value in indices[start : start + 15]))
    path.write_text("\n".join(lines) + "\n")


def adapt_mdp(source: Path, target: Path) -> None:
    text = source.read_text()
    text = re.sub(
        r"(?m)^(\s*tc_grps\s*=\s*).*$",
        r"\1SOLU_MEMB SOLV",
        text,
    )
    text = re.sub(
        r"(?m)^(\s*comm_grps\s*=\s*).*$",
        r"\1SOLU_MEMB SOLV",
        text,
    )
    target.write_text(text)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build a CHARMM36 peptide/POPE:POPG membrane system from a CHARMM-GUI template."
    )
    parser.add_argument("--template", default="memb_gromacs")
    parser.add_argument("--peptide", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--gmx", default="gmx_mpi")
    parser.add_argument("--forcefield", default="charmm36-jul2022")
    parser.add_argument(
        "--forcefield-dir",
        help="Absolute path to a complete CHARMM36 .ff directory. The directory is copied into the output.",
    )
    parser.add_argument(
        "--specbond-file",
        help="Optional absolute path to GROMACS global specbond.dat. Usually found under share/memb_gromacs/top.",
    )
    parser.add_argument("--z-offset", type=float, default=2.80)
    parser.add_argument(
        "--placement-mode",
        choices=["com_z_offset", "lowest_atom_to_upper_surface"],
        default="com_z_offset",
    )
    parser.add_argument("--lowest-atom-surface-distance", type=float, default=1.0)
    parser.add_argument(
        "--orientation-mode",
        choices=["original", "auto", "parallel_surface", "manual"],
        default="original",
    )
    parser.add_argument("--rotation-x", type=float, default=None)
    parser.add_argument("--rotation-y", type=float, default=None)
    parser.add_argument("--rotation-z", type=float, default=0.0)
    parser.add_argument("--auto-orient-step", type=float, default=30.0)
    parser.add_argument("--auto-orient-candidates", type=int, default=12)
    parser.add_argument("--overlap-cutoff", type=float, default=0.22)
    parser.add_argument("--min-lipid-distance", type=float, default=0.20)
    parser.add_argument("--auto-shift-step", type=float, default=0.05)
    parser.add_argument("--skip-genion", action="store_true")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    template = Path(args.template).resolve()
    peptide_pdb = Path(args.peptide).resolve()
    output = Path(args.output).resolve()
    forcefield_dir, forcefield_name, searched_roots = resolve_forcefield_dir(
        args.gmx, args.forcefield, args.forcefield_dir
    )
    specbond_file, specbond_candidates = resolve_specbond_file(
        args.gmx, forcefield_dir, args.specbond_file
    )
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}")
    output.mkdir(parents=True, exist_ok=True)

    required = [
        template / "step5_input.gro",
        template / "toppar",
        template / "step6.0_minimization.mdp",
        template / "step7_production.mdp",
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Missing template files: {missing}")
    if not peptide_pdb.exists():
        raise FileNotFoundError(peptide_pdb)

    report = {
        "template": str(template),
        "peptide_pdb": str(peptide_pdb),
        "gmx": args.gmx,
        "requested_forcefield": args.forcefield,
        "forcefield": forcefield_name,
        "forcefield_source": str(forcefield_dir),
        "forcefield_search_roots": [str(path) for path in searched_roots],
        "specbond_source": str(specbond_file),
        "specbond_search_candidates": [str(path) for path in specbond_candidates],
        "z_offset_nm": args.z_offset,
        "placement_mode": args.placement_mode,
        "lowest_atom_surface_distance_nm": args.lowest_atom_surface_distance,
        "orientation_mode": args.orientation_mode,
        "requested_rotation_x_deg": args.rotation_x,
        "requested_rotation_y_deg": args.rotation_y,
        "rotation_z_deg": args.rotation_z,
        "overlap_cutoff_nm": args.overlap_cutoff,
    }
    report["input_peptide"] = validate_input_pdb(peptide_pdb)

    local_forcefield = output / forcefield_dir.name
    shutil.copytree(forcefield_dir, local_forcefield)
    shutil.copytree(template / "toppar", output / "toppar")
    for source in sorted(template.glob("step6*.mdp")) + [template / "step7_production.mdp"]:
        adapt_mdp(source, output / source.name)
    shutil.copy2(Path(__file__).with_name("ions.mdp"), output / "ions.mdp")
    shutil.copy2(Path(__file__).with_name("run_md.sh"), output / "run_md.sh")

    peptide_work = output / "peptide_topology"
    peptide_work.mkdir()
    (peptide_work / local_forcefield.name).symlink_to(Path("..") / local_forcefield.name)
    shutil.copy2(specbond_file, peptide_work / "specbond.dat")
    prepared_pdb = peptide_work / "peptide_disulfide_input.pdb"
    report["disulfide_pdb_preparation"] = prepare_disulfide_pdb(
        peptide_pdb, prepared_pdb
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
            "-chainsep",
            "id_or_ter",
            "-merge",
            "no",
        ],
        cwd=peptide_work,
        log_name="pdb2gmx.log",
    )
    peptide_itp, peptide_molecule = copy_peptide_itps(peptide_work, output, peptide_top)
    report["peptide_moleculetype"] = peptide_molecule
    report["disulfide_topology"] = verify_disulfide(peptide_itp)

    _, membrane_atoms, box = read_gro(template / "step5_input.gro")
    _, peptide_atoms, _ = read_gro(peptide_work / "peptide.gro")
    center_z = membrane_center_z(membrane_atoms)
    surface_z = membrane_upper_surface_z(membrane_atoms)
    lipid_atoms = [atom for atom in membrane_atoms if atom.resname in LIPIDS]
    requested_offset = args.z_offset
    peptide_atoms, target, lipid_distance, placement_report = find_peptide_placement(
        peptide_atoms,
        lipid_atoms,
        box,
        center_z,
        surface_z,
        args.z_offset,
        args.rotation_z,
        args.rotation_x,
        args.rotation_y,
        args.orientation_mode,
        args.auto_orient_step,
        args.auto_orient_candidates,
        args.placement_mode,
        args.lowest_atom_surface_distance,
        args.min_lipid_distance,
        args.auto_shift_step,
    )
    kept_membrane, removed = remove_overlapping_solvent(
        membrane_atoms, peptide_atoms, box, args.overlap_cutoff
    )
    combined_atoms, peptide_atom_count = renumber_and_append(kept_membrane, peptide_atoms)
    preion_gro = output / "system_preion.gro"
    write_gro(
        preion_gro,
        "POPE:POPG membrane plus disulfide peptide before neutralization",
        combined_atoms,
        box,
    )
    counts = count_molecules(kept_membrane)
    write_topology(output / "topol.top", forcefield_name, counts, peptide_molecule)
    write_index(output / "index_preion.ndx", preion_gro, peptide_atom_count)

    report["membrane_center_z_nm"] = center_z
    report["membrane_upper_surface_z_nm"] = surface_z
    report["peptide_target_nm"] = target
    report["requested_z_offset_nm"] = requested_offset
    report["actual_z_offset_nm"] = target[2] - center_z
    report["placement"] = placement_report
    report["peptide_lipid_min_distance_nm"] = lipid_distance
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
    print(f"  cd {output} && GMX={args.gmx} bash run_md.sh")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

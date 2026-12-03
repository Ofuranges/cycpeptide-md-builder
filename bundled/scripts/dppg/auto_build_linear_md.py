#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

from auto_build_headtail_md import (
    STANDARD_AA,
    find_peptide_placement,
    parse_itp_sections,
    pdb_atom_key,
    pdb_element,
)
from auto_build_md import (
    LIPIDS,
    adapt_mdp,
    apply_peptide_posres_macros,
    apply_peptide_posres_relaxation_to_mdps,
    copy_peptide_itps,
    count_molecules,
    membrane_center_z,
    read_gro,
    remove_overlapping_solvent,
    renumber_and_append,
    resolve_forcefield_dir,
    run,
    write_gro,
    write_index,
)


def rename_pdb_atom(line: str, atom_name: str) -> str:
    return line[:12] + f"{atom_name:>4s}" + line[16:]


def parse_terminus_menus(output: str) -> dict[str, list[tuple[int, str]]]:
    menus: dict[str, list[tuple[int, str]]] = {"n": [], "c": []}
    current = None
    option_pattern = re.compile(r"^\s*(\d+)\s*:\s*(.+?)\s*$")
    for line in output.splitlines():
        lower = line.lower()
        if "select" in lower and "termin" in lower:
            if "start" in lower or "n-termin" in lower:
                current = "n"
            elif "end" in lower or "c-termin" in lower:
                current = "c"
            continue
        match = option_pattern.match(line)
        if current and match:
            menus[current].append((int(match.group(1)), match.group(2)))
    return menus


def select_option(
    options: list[tuple[int, str]], patterns: tuple[str, ...], label: str
) -> int:
    for index, name in options:
        normalized = re.sub(r"[^A-Z0-9+]+", "", name.upper())
        if any(re.search(pattern, normalized) for pattern in patterns):
            return index
    formatted = ", ".join(f"{index}: {name}" for index, name in options)
    raise ValueError(f"Could not find {label} terminal option. Available: {formatted}")


def probe_pdb2gmx_terminal_selection(
    command: list[str], work: Path, c_terminal_type: str
) -> tuple[int, int, str]:
    probe = command.copy()
    for option, value in (
        ("-o", "terminal_probe.gro"),
        ("-p", "terminal_probe.top"),
        ("-i", "terminal_probe_posre.itp"),
    ):
        probe[probe.index(option) + 1] = value
    probe.append("-ter")

    print(
        "+ probing pdb2gmx terminal menu with temporary selections",
        flush=True,
    )
    try:
        result = subprocess.run(
            probe,
            cwd=work,
            input="0\n0\n",
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=120,
        )
    except subprocess.TimeoutExpired as exc:
        output = exc.stdout or ""
        if isinstance(output, bytes):
            output = output.decode(errors="replace")
        (work / "pdb2gmx_terminal_probe.log").write_text(output)
        raise RuntimeError(
            "pdb2gmx terminal-menu probe timed out after 120 seconds. "
            "See peptide_topology/pdb2gmx_terminal_probe.log."
        ) from exc
    (work / "pdb2gmx_terminal_probe.log").write_text(result.stdout)
    menus = parse_terminus_menus(result.stdout)
    n_index = select_option(
        menus["n"],
        (r"NH3\+", r"NH3", r"PRONH2\+", r"CHARGED"),
        "charged N",
    )
    if c_terminal_type == "charged_carboxylate":
        c_patterns = (r"COO", r"CTER", r"CHARGED")
        c_label = "charged C-terminal carboxylate (COO-)"
    elif c_terminal_type == "amidated_ct2":
        c_patterns = (r"CT2", r"AMID", r"CONH2", r"NH2")
        c_label = "C-terminal amide (CT2)"
    else:
        raise ValueError(f"Unsupported C-terminal type: {c_terminal_type}")
    c_index = select_option(menus["c"], c_patterns, c_label)
    c_name = next(name for index, name in menus["c"] if index == c_index)
    return n_index, c_index, c_name


def prepare_linear_pdb(
    source: Path,
    target: Path,
    unmarked_c_terminus: str = "charged_carboxylate",
) -> dict:
    raw_atoms = []
    saw_model = False
    for raw in source.read_text(errors="replace").splitlines():
        if raw.startswith("MODEL"):
            if saw_model:
                break
            saw_model = True
            continue
        if raw.startswith("ENDMDL"):
            break
        if not raw.startswith(("ATOM  ", "HETATM")):
            continue
        line = raw.ljust(80)
        if line[16:17] not in {" ", "A"} or pdb_element(line) == "H":
            continue
        raw_atoms.append(line[:16] + " " + line[17:])
    if not raw_atoms:
        raise ValueError("No heavy peptide atoms were found in the linear PDB.")

    residues = []
    previous = None
    for line in raw_atoms:
        key = pdb_atom_key(line)
        if key != previous:
            residues.append(key)
            previous = key
    if len(residues) < 3:
        raise ValueError("Linear peptide PDB contains fewer than three residues.")
    chains = {residue[0] for residue in residues}
    if len(chains) != 1:
        raise ValueError(f"Expected one peptide chain, found: {sorted(chains)}")
    unsupported = sorted(
        {residue[2] for residue in residues if residue[2] not in STANDARD_AA}
    )
    if unsupported:
        raise ValueError(f"Unsupported residues: {unsupported}")

    first_residue = residues[0]
    last_residue = residues[-1]
    normalized = []
    renamed_terminal_atoms = {}
    for line in raw_atoms:
        key = pdb_atom_key(line)
        atom_name = line[12:16].strip().upper()
        if key == last_residue and atom_name == "OT1":
            line = rename_pdb_atom(line, "O")
            renamed_terminal_atoms["OT1"] = "O"
        elif key == last_residue and atom_name == "OT2":
            line = rename_pdb_atom(line, "OXT")
            renamed_terminal_atoms["OT2"] = "OXT"
        normalized.append(line)

    for residue in residues:
        names = {
            line[12:16].strip().upper()
            for line in normalized
            if pdb_atom_key(line) == residue
        }
        required = {"N", "CA", "C", "O"}
        missing = required.difference(names)
        if missing:
            raise ValueError(f"Residue {residue} is missing backbone atoms: {sorted(missing)}")
    last_names = {
        line[12:16].strip().upper()
        for line in normalized
        if pdb_atom_key(line) == last_residue
    }
    if "OXT" in last_names:
        c_terminal_type = "charged_carboxylate"
        c_terminal_inference = "explicit_OXT_or_OT2"
    elif "NT" in last_names:
        c_terminal_type = "amidated_ct2"
        c_terminal_inference = "explicit_NT"
    else:
        if unmarked_c_terminus not in {"charged_carboxylate", "amidated_ct2"}:
            raise ValueError(f"Unsupported unmarked C-terminal type: {unmarked_c_terminus}")
        c_terminal_type = unmarked_c_terminus
        c_terminal_inference = "inferred_from_command_line_default"

    output = []
    for serial, line in enumerate(normalized, start=1):
        output.append((f"{line[:6]}{serial:5d}{line[11:]}").rstrip())
    output.extend(["TER", "END"])
    target.write_text("\n".join(output) + "\n")
    return {
        "residue_count": len(residues),
        "chain_id": next(iter(chains)),
        "first_residue": first_residue,
        "last_residue": last_residue,
        "removed_input_hydrogens": True,
        "renamed_terminal_atoms": renamed_terminal_atoms,
        "n_terminal_type": "charged_ammonium",
        "c_terminal_type": c_terminal_type,
        "c_terminal_inference": c_terminal_inference,
    }


def verify_linear_topology(itp_path: Path, c_terminal_type: str) -> dict:
    sections = parse_itp_sections(itp_path)
    residues: dict[int, dict[str, int]] = {}
    charge = 0.0
    for fields in sections.get("atoms", []):
        if len(fields) < 7:
            continue
        atom_id = int(fields[0])
        residue_number = int(fields[2])
        atom_name = fields[4].upper()
        charge += float(fields[6])
        residues.setdefault(residue_number, {})[atom_name] = atom_id
    first_residue = min(residues)
    last_residue = max(residues)
    first_n = residues[first_residue].get("N")
    last_c = residues[last_residue].get("C")
    if first_n is None or last_c is None:
        raise ValueError("Could not identify linear terminal N and C atoms.")

    bonds = set()
    for fields in sections.get("bonds", []):
        try:
            bonds.add(tuple(sorted((int(fields[0]), int(fields[1])))))
        except (ValueError, IndexError):
            continue
    if tuple(sorted((first_n, last_c))) in bonds:
        raise ValueError("Linear topology unexpectedly contains a head-to-tail bond.")

    first_names = sorted(residues[first_residue])
    last_names = sorted(residues[last_residue])
    if c_terminal_type == "amidated_ct2" and "NT" not in last_names:
        raise ValueError(
            "Requested a C-terminal amide, but the generated topology has no NT atom."
        )
    if c_terminal_type == "charged_carboxylate" and not {
        "OT1",
        "OT2",
    }.issubset(last_names):
        raise ValueError(
            "Requested a charged C-terminal carboxylate, but the generated "
            f"topology does not contain both OT1 and OT2: {last_names}"
        )
    integer_deviation = abs(charge - round(charge))
    if integer_deviation > 0.05:
        raise ValueError(f"Linear peptide charge {charge:.5f} is not near an integer.")
    return {
        "headtail_bond_absent": True,
        "first_residue_atom_names": first_names,
        "last_residue_atom_names": last_names,
        "c_terminal_type": c_terminal_type,
        "peptide_total_charge": charge,
        "peptide_total_charge_nearest_integer": int(round(charge)),
    }


def write_linear_topology(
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
        "DPPG membrane with linear peptide",
        "",
        "[ molecules ]",
        "; Compound        #mols",
    ]
    for molecule in ("DPPG", "POT", "CLA", "TIP3"):
        lines.append(f"{molecule:<18s}{molecule_counts.get(molecule, 0)}")
    lines.append(f"{peptide_molecule:<18s}1")
    path.write_text("\n".join(lines) + "\n")


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Build a linear CHARMM36 peptide/DPPG membrane system."
    )
    p.add_argument("--template", default="memb_gromacs")
    p.add_argument(
        "--mdp-source",
        default=None,
        help=(
            "Directory containing step6.0_minimization.mdp, step6.*_equilibration.mdp, "
            "and step7_production.mdp. Defaults to --template."
        ),
    )
    p.add_argument("--peptide", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--gmx", default="gmx_mpi")
    p.add_argument("--forcefield", default="charmm36-jul2022")
    p.add_argument("--forcefield-dir", required=True)
    p.add_argument(
        "--peptide-posres-profile",
        choices=("default", "article_equal"),
        default="default",
        help=(
            "Schedule used to inject peptide heavy-atom restraint macros into "
            "step6.* MDP files."
        ),
    )
    p.add_argument(
        "--unmarked-c-terminus",
        choices=("charged_carboxylate", "amidated_ct2"),
        default="charged_carboxylate",
        help=(
            "How to treat a model PDB whose final residue contains only C/O and "
            "has neither OXT/OT2 nor NT. The default creates the standard charged "
            "NH3+/COO- linear peptide termini."
        ),
    )
    p.add_argument("--z-offset", type=float, default=2.50)
    p.add_argument("--rotation-x", type=float, default=None)
    p.add_argument("--rotation-y", type=float, default=None)
    p.add_argument("--rotation-z", type=float, default=0.0)
    p.add_argument("--auto-orient-step", type=float, default=30.0)
    p.add_argument("--auto-orient-candidates", type=int, default=12)
    p.add_argument(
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
    p.add_argument(
        "--auto-min-z-fallback",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "If the requested PCA orientation cannot fit above the membrane at the "
            "fixed surface distance, search lower-Z-span orientations while keeping "
            "the membrane distance and face-direction rules unchanged."
        ),
    )
    p.add_argument("--overlap-cutoff", type=float, default=0.22)
    p.add_argument("--min-lipid-distance", type=float, default=0.20)
    p.add_argument(
        "--box-margin-nm",
        type=float,
        default=0.15,
        help=(
            "Minimum Cartesian clearance between peptide atoms and a box edge. "
            "This guard does not change the requested peptide-membrane distance."
        ),
    )
    p.add_argument("--auto-shift-step", type=float, default=0.05)
    p.add_argument(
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
    p.add_argument(
        "--lowest-atom-surface-distance",
        type=float,
        default=None,
        help=(
            "Distance in nm from peptide lowest atom to the upper leaflet phosphorus "
            "plane when --placement-mode lowest_atom_to_upper_p is used. Defaults to "
            "--z-offset if omitted."
        ),
    )
    p.add_argument(
        "--charge-face-to-membrane",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "After orienting the peptide parallel to the membrane, flip it if needed "
            "so the Lys/Arg-rich positive face points toward the membrane."
        ),
    )
    p.add_argument("--skip-genion", action="store_true")
    return p


def main() -> None:
    args = parser().parse_args()
    if not 0.0 <= args.box_margin_nm < 0.5:
        raise ValueError("--box-margin-nm must be in [0, 0.5) nm.")
    template = Path(args.template).resolve()
    mdp_source = Path(args.mdp_source).resolve() if args.mdp_source else template
    peptide_pdb = Path(args.peptide).resolve()
    output = Path(args.output).resolve()
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}")
    output.mkdir(parents=True, exist_ok=True)
    forcefield_dir, forcefield_name, searched = resolve_forcefield_dir(
        args.gmx, args.forcefield, args.forcefield_dir
    )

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
        "topology": "linear_peptide_charged_termini",
        "template": str(template),
        "mdp_source": str(mdp_source),
        "equilibration_mdp_count": len(equilibration_mdps),
        "peptide_pdb": str(peptide_pdb),
        "forcefield": forcefield_name,
        "forcefield_source": str(forcefield_dir),
        "forcefield_search_roots": [str(path) for path in searched],
        "requested_z_offset_nm": args.z_offset,
        "requested_rotation_x_deg": args.rotation_x,
        "requested_rotation_y_deg": args.rotation_y,
        "rotation_z_deg": args.rotation_z,
        "requested_orientation_mode": args.orientation_mode,
        "requested_auto_min_z_fallback": args.auto_min_z_fallback,
        "requested_charge_face_to_membrane": args.charge_face_to_membrane,
        "box_boundary_margin_nm": args.box_margin_nm,
        "peptide_posres_profile": args.peptide_posres_profile,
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

    work = output / "peptide_topology"
    work.mkdir()
    (work / local_forcefield.name).symlink_to(Path("..") / local_forcefield.name)
    (work / "specbond.dat").write_text("0\n")
    prepared = work / "peptide_linear_input.pdb"
    report["linear_pdb_preparation"] = prepare_linear_pdb(
        peptide_pdb,
        prepared,
        args.unmarked_c_terminus,
    )

    peptide_top = work / "peptide_generated.top"
    pdb2gmx_command = [
        args.gmx,
        "pdb2gmx",
        "-f",
        prepared.name,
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
        "-chainsep",
        "id_or_ter",
        "-merge",
        "no",
    ]
    c_terminal_type = report["linear_pdb_preparation"]["c_terminal_type"]
    n_index, c_index, c_name = probe_pdb2gmx_terminal_selection(
        pdb2gmx_command, work, c_terminal_type
    )
    report["pdb2gmx_terminal_selection"] = {
        "n_terminal_index": n_index,
        "c_terminal_index": c_index,
        "c_terminal_name": c_name,
    }
    run(
        pdb2gmx_command + ["-ter"],
        cwd=work,
        stdin=f"{n_index}\n{c_index}\n",
        log_name="pdb2gmx.log",
    )
    peptide_itp, peptide_molecule = copy_peptide_itps(work, output, peptide_top)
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
    report["linear_topology"] = verify_linear_topology(
        peptide_itp, c_terminal_type
    )

    _, membrane, box = read_gro(template / "step5_input.gro")
    _, peptide, _ = read_gro(work / "peptide.gro")
    center_z = membrane_center_z(membrane)
    lipids = [atom for atom in membrane if atom.resname in LIPIDS]
    peptide, target, lipid_distance, placement = find_peptide_placement(
        peptide,
        lipids,
        box,
        center_z,
        args.z_offset,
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
        False,
        args.box_margin_nm,
        args.auto_min_z_fallback,
    )
    kept, removed = remove_overlapping_solvent(
        membrane, peptide, box, args.overlap_cutoff
    )
    combined, peptide_atom_count = renumber_and_append(kept, peptide)
    preion = output / "system_preion.gro"
    write_gro(
        preion,
        "DPPG membrane plus linear peptide before neutralization",
        combined,
        box,
    )
    counts = count_molecules(kept)
    write_linear_topology(
        output / "topol.top", forcefield_name, counts, peptide_molecule
    )
    write_index(output / "index_preion.ndx", preion, peptide_atom_count)
    report.update(
        {
            "membrane_center_z_nm": center_z,
            "peptide_target_nm": target,
            "actual_z_offset_nm": target[2] - center_z,
            "peptide_lipid_min_distance_nm": lipid_distance,
            "placement": placement,
            "removed_overlapping_residues": dict(removed),
            "preion_molecule_counts": dict(counts),
            "peptide_atom_count": peptide_atom_count,
        }
    )

    final_gro = output / "system_ions.gro"
    if args.skip_genion:
        shutil.copy2(preion, final_gro)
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
                preion.name,
                "-r",
                preion.name,
                "-p",
                "topol.top",
                "-n",
                "index_preion.ndx",
                "-o",
                "ions.tpr",
                "-maxwarn",
                "1",
            ],
            output,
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
            output,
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
            "-maxwarn",
            "1",
        ],
        output,
        log_name="grompp_minimization.log",
    )
    (output / "build_report.json").write_text(json.dumps(report, indent=2))
    print(f"\nBuild completed: {output}")
    if len(equilibration_mdps) == 1:
        print(f"Next: cd {output} && GMX={args.gmx} bash run_md_dppg_200ns.sh")
    else:
        print(f"Next: cd {output} && GMX={args.gmx} bash run_md_dppg_200ns.sh")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise

import argparse
import json
import math
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

try:
    from Bio.Data.IUPACData import protein_letters_3to1
    from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
except ImportError:  # pragma: no cover - allows importing pure helpers without Biopython
    protein_letters_3to1 = {}
    MMCIFParser = PDBIO = PDBParser = Select = MMCIF2Dict = None

AA_1_TO_3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}

STANDARD_PROTEIN_3LETTER = set(AA_1_TO_3.values()).union(
    {"MSE", "HID", "HIE", "HIP", "CYX", "ASH", "GLH"}
)

WATER_RESNAMES = {"HOH", "WAT", "DOD", "TIP", "TIP3", "SOL", "H2O"}

BUFFER_AND_SOLVENT_RESNAMES = {
    # Monovalent / halide / common crystallization counter-ions
    "NA", "CL", "K", "BR", "IOD", "F", "CS", "RB", "LI", "NH4",
    # Polyatomic buffer anions & acids
    "SO4", "PO4", "NO3", "CO3", "HCO", "ACT", "ACY", "FMT", "CIT", "FLC",
    "TAR", "TLA", "MLI", "SCN", "AZI", "BCT", "CAC", "SUL", "SO3", "HPO",
    "PI", "2PO", "POP",
    # Buffer molecules & cryoprotectants
    "TRS", "MES", "EPE", "HEP", "MOPS", "MPO", "BIS", "BTB", "B3P",
    "GOL", "EDO", "PEG", "PGE", "1PE", "P6G", "PG4", "2PE", "PE4", "PE8",
    "MPD", "MRD", "DMS", "DMSO", "DIO", "BME", "DTT", "DTU",
    "IPA", "EOH", "MOH", "ACE", "NME", "URE", "GAI", "UNX", "UNL",
}

STRUCTURAL_METAL_RESNAMES = {
    "ZN", "FE", "FE2", "MG", "MN", "CU", "CU1", "CO", "3CO",
    "NI", "3NI", "CA", "CD", "MO", "W", "V", "CR", "HG",
    "PT", "AU", "AG", "SR", "BA", "FES", "SF4", "F3S",
}

COORDINATING_ELEMENTS = {"N", "O", "S", "SE"}
METAL_COORD_CUTOFF_ANGSTROM = 3.2


@dataclass
class RetainedMetalAtom:
    """Clean representation of a structural metal atom retained for the isolated chain."""
    atom_name: str
    resname: str
    orig_chain: str
    orig_resseq: int
    x: float
    y: float
    z: float
    occupancy: float
    bfactor: float
    element: str
    min_dist_to_chain: float


def normalize_residue_name(residue_name: Optional[str]) -> str:
    if residue_name is None:
        return ""
    name = str(residue_name).strip().upper()
    if not name:
        return ""
    if len(name) == 1:
        return name if name in AA_1_TO_3 else name
    if len(name) == 3:
        if name in protein_letters_3to1:
            return protein_letters_3to1[name]
        for k, v in AA_1_TO_3.items():
            if v == name:
                return k
    return name[0]


def classify_hetatm(resname: str, hetflag: str = "H_") -> str:
    """
    Classifies a HETATM residue name into one of:
      - 'water'
      - 'buffer_or_solvent'
      - 'structural_metal'
      - 'other_ligand'
    """
    name = resname.strip().upper()
    if hetflag == "W" or name in WATER_RESNAMES:
        return "water"
    if name in BUFFER_AND_SOLVENT_RESNAMES:
        return "buffer_or_solvent"
    if name in STRUCTURAL_METAL_RESNAMES:
        return "structural_metal"
    return "other_ligand"


def get_row_target_aa(row: dict[str, Any]) -> str:
    """Extract canonical single-letter AA, prioritizing real_residue."""
    keys_to_check = [
        "real_residue",
        "retromutate_to",
        "canonical_residue",
        "recorded_residue",
        "observed_residue",
        "residue",
    ]
    for key in keys_to_check:
        val = row.get(key)
        if val is not None:
            norm = normalize_residue_name(val)
            if norm and norm != "X":
                return norm
    return ""


def load_residue_table(path: Optional[Path]) -> Optional[list[dict[str, Any]]]:
    if path is None or not path.exists():
        return None
    if path.suffix.lower() != ".json":
        return None
    with path.open() as handle:
        payload = json.load(handle)
    if isinstance(payload, list):
        return payload
    if isinstance(payload, dict):
        for key in ("residue_table", "rows", "data"):
            value = payload.get(key)
            if isinstance(value, list):
                return value
    return None


def _to_list(val: Any) -> list[Any]:
    if val is None:
        return []
    return val if isinstance(val, list) else [val]


def parse_cif_metal_coordination(cif_path: Path, target_chain: str) -> set[tuple[str, int, str]]:
    """
    Parses `_struct_conn` entries with `conn_type_id == 'metalc'` from an mmCIF file
    and returns `(auth_asym_id, auth_seq_id, comp_id)` tuples for structural metals
    explicitly coordinated to `target_chain`.
    """
    coordinated: set[tuple[str, int, str]] = set()
    if MMCIF2Dict is None or cif_path.suffix.lower() not in (".cif", ".mmcif"):
        return coordinated

    try:
        cif_dict = MMCIF2Dict(str(cif_path))
    except Exception:
        return coordinated

    conn_types = _to_list(cif_dict.get("_struct_conn.conn_type_id"))
    if not conn_types:
        return coordinated

    p1_chains = _to_list(cif_dict.get("_struct_conn.ptnr1_auth_asym_id"))
    p1_seqs = _to_list(cif_dict.get("_struct_conn.ptnr1_auth_seq_id"))
    p1_comps = _to_list(cif_dict.get("_struct_conn.ptnr1_auth_comp_id"))
    p2_chains = _to_list(cif_dict.get("_struct_conn.ptnr2_auth_asym_id"))
    p2_seqs = _to_list(cif_dict.get("_struct_conn.ptnr2_auth_seq_id"))
    p2_comps = _to_list(cif_dict.get("_struct_conn.ptnr2_auth_comp_id"))

    for idx, ctype in enumerate(conn_types):
        if str(ctype).strip().lower() != "metalc":
            continue
        if idx >= min(len(p1_chains), len(p1_seqs), len(p1_comps), len(p2_chains), len(p2_seqs), len(p2_comps)):
            continue
        c1, s1, comp1 = str(p1_chains[idx]).strip(), str(p1_seqs[idx]).strip(), str(p1_comps[idx]).strip().upper()
        c2, s2, comp2 = str(p2_chains[idx]).strip(), str(p2_seqs[idx]).strip(), str(p2_comps[idx]).strip().upper()

        if comp1 in STRUCTURAL_METAL_RESNAMES and c2 == target_chain:
            try:
                coordinated.add((c1, int(s1), comp1))
            except ValueError:
                pass
        elif comp2 in STRUCTURAL_METAL_RESNAMES and c1 == target_chain:
            try:
                coordinated.add((c2, int(s2), comp2))
            except ValueError:
                pass

    return coordinated


def select_target_chain(
    model,
    residue_rows: list[dict[str, Any]],
    preferred_chain: Optional[str] = None,
) -> str:
    """Determines the single biological protein chain to isolate from `model`."""
    available_chains = {chain.id: chain for chain in model.get_chains()}
    if not available_chains:
        raise ValueError("Structure model contains no chains.")

    if preferred_chain and preferred_chain in available_chains:
        return preferred_chain

    # Prefer the chain specified in the residue table
    for row in residue_rows:
        ch = str(row.get("chainID") or row.get("chain_id") or "").strip()
        if ch and ch in available_chains:
            return ch

    # Fallback: first chain containing standard amino acid residues
    for chain_id, chain in available_chains.items():
        for res in chain:
            hetflag = res.id[0]
            if hetflag == " " and res.resname.strip().upper() in STANDARD_PROTEIN_3LETTER:
                return chain_id

    return next(iter(available_chains.keys()))


def _euclidean_distance(coord_a, coord_b) -> float:
    dx = float(coord_a[0]) - float(coord_b[0])
    dy = float(coord_a[1]) - float(coord_b[1])
    dz = float(coord_a[2]) - float(coord_b[2])
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def _atom_element(atom) -> str:
    el = (getattr(atom, "element", "") or "").strip().upper()
    if el:
        return el
    name = atom.get_name().strip().upper()
    return "".join(ch for ch in name if ch.isalpha())[:2]


def extract_coordinated_structural_metals(
    model,
    target_chain_id: str,
    target_aa_map: dict[tuple[str, int], str],
    cif_coordinated_metals: Optional[set[tuple[str, int, str]]] = None,
    coord_cutoff: float = METAL_COORD_CUTOFF_ANGSTROM,
) -> tuple[list[RetainedMetalAtom], dict[str, int]]:
    """
    Identifies structural metal ions coordinated to `target_chain_id` while stripping
    crystallographic waters, buffer ions, non-metal ligands, and metals belonging to
    other chains in the asymmetric unit.

    Returns:
      (retained_metals, stats_dict)
    """
    cif_coordinated_metals = cif_coordinated_metals or set()

    # Collect coordinating heavy atoms (N, O, S, Se) per polymer chain
    chain_coord_atoms: dict[str, list[tuple[float, float, float]]] = {}
    for chain in model.get_chains():
        coords = []
        for res in chain:
            hetflag, seqnum, _ = res.id
            resname = res.resname.strip().upper()
            is_protein_res = (
                (hetflag == " " and resname in STANDARD_PROTEIN_3LETTER)
                or (chain.id, seqnum) in target_aa_map
            )
            if not is_protein_res:
                continue
            for atom in res:
                if _atom_element(atom) in COORDINATING_ELEMENTS:
                    coords.append(tuple(float(v) for v in atom.get_coord()))
        if coords:
            chain_coord_atoms[chain.id] = coords

    target_coords = chain_coord_atoms.get(target_chain_id, [])
    other_chain_coords = [
        (cid, coords) for cid, coords in chain_coord_atoms.items() if cid != target_chain_id
    ]

    stats = {
        "waters_stripped": 0,
        "buffer_ions_stripped": 0,
        "other_ligands_stripped": 0,
        "other_chain_metals_stripped": 0,
        "uncoordinated_metals_stripped": 0,
        "structural_metals_retained": 0,
    }
    retained: list[RetainedMetalAtom] = []

    for chain in model.get_chains():
        for res in chain:
            hetflag, seqnum, _ = res.id
            resname = res.resname.strip().upper()

            # Skip protein residues (handled separately by CleanStructureSelect)
            if (hetflag == " " and resname in STANDARD_PROTEIN_3LETTER) or (chain.id, seqnum) in target_aa_map:
                continue

            category = classify_hetatm(resname, hetflag)
            if category == "water":
                stats["waters_stripped"] += 1
                continue
            if category == "buffer_or_solvent":
                stats["buffer_ions_stripped"] += 1
                continue
            if category == "other_ligand":
                stats["other_ligands_stripped"] += 1
                continue

            # category == "structural_metal"
            atoms = list(res.get_atoms())
            if not atoms:
                continue

            # Compute closest distance from any atom of this metal residue to target_chain
            min_dist_target = float("inf")
            for atom in atoms:
                ac = tuple(float(v) for v in atom.get_coord())
                for tc in target_coords:
                    d = _euclidean_distance(ac, tc)
                    if d < min_dist_target:
                        min_dist_target = d

            # Also check closest distance to any other protein chain in the asymmetric unit
            min_dist_other = float("inf")
            for _, ocoords in other_chain_coords:
                for atom in atoms:
                    ac = tuple(float(v) for v in atom.get_coord())
                    for oc in ocoords:
                        d = _euclidean_distance(ac, oc)
                        if d < min_dist_other:
                            min_dist_other = d

            in_cif_metalc = (chain.id, int(seqnum), resname) in cif_coordinated_metals
            spatially_coordinated = (
                min_dist_target <= coord_cutoff and min_dist_target <= min_dist_other + 0.25
            )

            # Reject metals clearly belonging to another protein chain (e.g. chains B-F in 7U5Y)
            if chain.id != target_chain_id and chain.id in chain_coord_atoms and not in_cif_metalc:
                stats["other_chain_metals_stripped"] += 1
                continue

            if not (in_cif_metalc or spatially_coordinated):
                if min_dist_other < min_dist_target and min_dist_other <= coord_cutoff:
                    stats["other_chain_metals_stripped"] += 1
                else:
                    stats["uncoordinated_metals_stripped"] += 1
                continue

            # Retain all atoms of this structural metal / metal cluster
            for atom in atoms:
                coord = atom.get_coord()
                occ = atom.get_occupancy()
                bfac = atom.get_bfactor()
                retained.append(
                    RetainedMetalAtom(
                        atom_name=atom.get_name().strip(),
                        resname=resname,
                        orig_chain=chain.id,
                        orig_resseq=int(seqnum),
                        x=float(coord[0]),
                        y=float(coord[1]),
                        z=float(coord[2]),
                        occupancy=float(occ) if occ is not None else 1.0,
                        bfactor=float(bfac) if bfac is not None else 0.0,
                        element=_atom_element(atom),
                        min_dist_to_chain=min_dist_target,
                    )
                )
            stats["structural_metals_retained"] += 1

    return retained, stats


def format_metal_hetatm_line(
    serial: int,
    metal: RetainedMetalAtom,
    chain_id: str,
    resseq: int,
) -> str:
    """Formats a RetainedMetalAtom as a standard 80-column PDB HETATM record."""
    atom_name = metal.atom_name
    if len(atom_name) <= 2 and metal.element.upper() == atom_name.upper():
        atom_field = f"{atom_name:<2}  "
    elif len(atom_name) < 4:
        atom_field = f" {atom_name:<3}"
    else:
        atom_field = atom_name[:4]

    resname_field = f"{metal.resname:>3}"
    chain_field = (chain_id or "A")[0]
    elem_field = f"{metal.element:>2}"
    return (
        f"HETATM{serial:5d} {atom_field:4s} {resname_field:3s} {chain_field:1s}{resseq:4d}    "
        f"{metal.x:8.3f}{metal.y:8.3f}{metal.z:8.3f}{metal.occupancy:6.2f}{metal.bfactor:6.2f}"
        f"          {elem_field:2s}\n"
    )


def append_structural_metals_to_pdb(
    pdb_path: Path,
    retained_metals: list[RetainedMetalAtom],
    target_chain_id: str,
) -> None:
    """
    Appends retained structural metal HETATM records to `pdb_path` with clean sequential
    atom serial numbers and non-colliding residue sequence numbers on `target_chain_id`.
    """
    if not retained_metals:
        return

    lines = pdb_path.read_text().splitlines(keepends=True)
    kept_lines: list[str] = []
    max_serial = 0
    max_resseq = 0
    last_record_is_ter = False

    for line in lines:
        if line.startswith("END"):
            continue
        if line.startswith(("ATOM  ", "HETATM")):
            try:
                max_serial = max(max_serial, int(line[6:11].strip()))
            except ValueError:
                pass
            try:
                max_resseq = max(max_resseq, int(line[22:26].strip()))
            except ValueError:
                pass
            last_record_is_ter = False
        elif line.startswith("TER"):
            last_record_is_ter = True
        kept_lines.append(line)

    if not last_record_is_ter:
        max_serial += 1
        kept_lines.append(f"TER   {max_serial:5d}\n")

    # Group atoms belonging to the same original metal residue (e.g., FES/SF4 clusters vs single ZN)
    resseq_map: dict[tuple[str, int, str], int] = {}
    next_resseq = max_resseq + 1

    for metal in retained_metals:
        key = (metal.orig_chain, metal.orig_resseq, metal.resname)
        if key not in resseq_map:
            resseq_map[key] = next_resseq
            next_resseq += 1
        max_serial += 1
        kept_lines.append(
            format_metal_hetatm_line(
                serial=max_serial,
                metal=metal,
                chain_id=target_chain_id,
                resseq=resseq_map[key],
            )
        )

    kept_lines.append("END\n")
    pdb_path.write_text("".join(kept_lines))


def preprocess_structure(
    input_path: Path,
    residue_rows: list[dict[str, Any]],
    output_pdb_path: Path,
    preferred_chain: Optional[str] = None,
) -> tuple[str, list[RetainedMetalAtom], dict[str, int]]:
    """
    Pre-processes input PDB/CIF with Biopython:
    1. Isolates a single biological protein chain (model 0, `target_chain_id`).
    2. Replaces non-standard/modified residues (e.g., SNM -> SER, MLY -> LYS) based on real_residue
       and converts their HETATM records into standard ATOM records.
    3. Strips crystallographic waters, buffer/crystallization ions, non-metal ligands,
       and all other polymer chains.
    4. Extracts and returns structural metal ions coordinated to the isolated biological chain.
    """
    if MMCIFParser is None or PDBParser is None or PDBIO is None:
        raise RuntimeError("Biopython is required for structure preprocessing.")

    if input_path.suffix.lower() in (".cif", ".mmcif"):
        parser = MMCIFParser(QUIET=True)
    else:
        parser = PDBParser(QUIET=True)

    structure = parser.get_structure(input_path.stem, str(input_path))
    first_model = next(iter(structure.get_models()))
    first_model_id = first_model.id

    target_chain_id = select_target_chain(first_model, residue_rows, preferred_chain=preferred_chain)

    target_aa_map: dict[tuple[str, int], str] = {}
    for row in residue_rows:
        chain = str(row.get("chainID") or row.get("chain_id") or target_chain_id).strip()
        if chain != target_chain_id:
            continue
        seqnum = row.get("seqnum")
        if seqnum is None:
            continue
        try:
            seqnum = int(seqnum)
        except (TypeError, ValueError):
            continue

        target_1letter = get_row_target_aa(row)
        if target_1letter:
            target_3letter = AA_1_TO_3.get(target_1letter, "ALA")
            target_aa_map[(chain, seqnum)] = target_3letter

    cif_metalc = parse_cif_metal_coordination(input_path, target_chain_id)
    retained_metals, stats = extract_coordinated_structural_metals(
        first_model,
        target_chain_id=target_chain_id,
        target_aa_map=target_aa_map,
        cif_coordinated_metals=cif_metalc,
    )

    class CleanStructureSelect(Select):
        def accept_model(self, model):
            return 1 if model.id == first_model_id else 0

        def accept_chain(self, chain):
            return 1 if chain.id == target_chain_id else 0

        def accept_residue(self, residue):
            hetflag, seqnum, icode = residue.id
            chain = residue.get_parent().id
            if chain != target_chain_id:
                return 0

            # Mutate modified residue to standard AA and convert HETATM -> ATOM
            if (chain, seqnum) in target_aa_map:
                residue.resname = target_aa_map[(chain, seqnum)]
                residue.id = (" ", seqnum, icode)
                return 1

            # Keep standard protein residues on the isolated biological chain
            if hetflag == " " and residue.resname.strip().upper() in STANDARD_PROTEIN_3LETTER:
                return 1

            return 0

        def accept_atom(self, atom):
            if atom.is_disordered():
                return 1 if atom.get_altloc() in (" ", "", "A") else 0
            return 1

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(output_pdb_path), CleanStructureSelect())

    print(
        f"Isolated biological chain '{target_chain_id}' | "
        f"Retained structural metals: {stats['structural_metals_retained']} | "
        f"Stripped waters: {stats['waters_stripped']}, "
        f"buffer/solvent ions: {stats['buffer_ions_stripped']}, "
        f"other-chain metals: {stats['other_chain_metals_stripped']}, "
        f"other ligands: {stats['other_ligands_stripped']}"
    )
    return target_chain_id, retained_metals, stats


def parse_pdb_label(pdb_label: Optional[str], previous_chain: str, previous_resi: Optional[int]) -> tuple[str, int]:
    if not pdb_label:
        return previous_chain, (previous_resi + 1) if previous_resi is not None else 1

    parts = pdb_label.strip().split()
    if not parts:
        return previous_chain, (previous_resi + 1) if previous_resi is not None else 1

    chain = None
    resi = None
    for part in parts:
        try:
            resi = int(part)
            break
        except ValueError:
            continue

    for part in parts:
        try:
            int(part)
        except ValueError:
            chain = part
            break

    if chain is None:
        chain = previous_chain
    if resi is None:
        resi = (previous_resi + 1) if previous_resi is not None else 1

    return chain, resi


def build_gap_list(pose, residue_rows: list[dict[str, Any]], target_chain_id: Optional[str] = None) -> list[dict[str, Any]]:
    gaps = []
    pose2pdb = pose.pdb_info().pose2pdb

    table_chains: dict[str, list[int]] = {}
    for row in residue_rows:
        ch = str(row.get("chainID") or row.get("chain_id") or "A").strip()
        if target_chain_id and ch != target_chain_id:
            continue
        sq = row.get("seqnum")
        if sq is not None:
            try:
                table_chains.setdefault(ch, []).append(int(sq))
            except (TypeError, ValueError):
                pass

    chain_pose_residues: dict[str, list[tuple[int, int]]] = {}
    previous_chain = ""
    previous_resi = None

    for residue in pose.residues:
        seqpos = residue.seqpos()
        if residue.is_ligand() or residue.is_metal():
            continue

        pdb_label = pose2pdb(seqpos)
        chain, resi = parse_pdb_label(pdb_label, previous_chain, previous_resi)
        previous_chain = chain
        previous_resi = resi

        chain_pose_residues.setdefault(chain, []).append((seqpos, resi))

    for chain, pose_res_list in chain_pose_residues.items():
        if not pose_res_list:
            continue

        pose_res_list.sort(key=lambda x: x[0])
        first_pose_pos, first_resi = pose_res_list[0]
        last_pose_pos, last_resi = pose_res_list[-1]

        expected_seqnums = table_chains.get(chain, [])
        if expected_seqnums:
            min_table_seq = min(expected_seqnums)
            max_table_seq = max(expected_seqnums)

            if first_resi > min_table_seq:
                gaps.append({
                    "type": "n_term",
                    "chain": chain,
                    "start": min_table_seq,
                    "end": first_resi - 1,
                    "anchor_pose_idx": first_pose_pos,
                })

            if last_resi < max_table_seq:
                gaps.append({
                    "type": "c_term",
                    "chain": chain,
                    "start": last_resi + 1,
                    "end": max_table_seq,
                    "anchor_pose_idx": last_pose_pos,
                })

        for i in range(len(pose_res_list) - 1):
            curr_pose_pos, curr_resi = pose_res_list[i]
            next_pose_pos, next_resi = pose_res_list[i + 1]

            if next_resi > curr_resi + 1:
                gaps.append({
                    "type": "internal",
                    "chain": chain,
                    "start": curr_resi + 1,
                    "end": next_resi - 1,
                    "anchor_pose_idx": curr_pose_pos,
                })

    return gaps


def get_gap_sequence(rows: list[dict[str, Any]], chain: str, start: int, end: int) -> str:
    valid_rows = []
    for row in rows:
        row_chain = str(row.get("chainID") or row.get("chain_id") or "A").strip()
        if row_chain != chain:
            continue
        seqnum = row.get("seqnum")
        if seqnum is None:
            continue
        try:
            seqnum = int(seqnum)
        except (TypeError, ValueError):
            continue
        if start <= seqnum <= end:
            valid_rows.append((seqnum, row))

    valid_rows.sort(key=lambda x: x[0])
    return "".join(get_row_target_aa(row) for _, row in valid_rows)


def insert_missing_residues(pose, residue_rows: list[dict[str, Any]], target_chain_id: Optional[str] = None):
    import pyrosetta

    gaps = build_gap_list(pose, residue_rows, target_chain_id=target_chain_id)
    if not gaps:
        print("No missing residue gaps detected.")
        return pose

    cm = pyrosetta.rosetta.core.chemical.ChemicalManager.get_instance()
    rts = cm.residue_type_set("fa_standard")
    rm_upper = pyrosetta.rosetta.core.conformation.remove_upper_terminus_type_from_conformation_residue
    rm_lower = pyrosetta.rosetta.core.conformation.remove_lower_terminus_type_from_conformation_residue

    gaps.sort(key=lambda g: g["anchor_pose_idx"], reverse=True)

    for gap in gaps:
        gap_type = gap["type"]
        chain = gap["chain"]
        start = gap["start"]
        end = gap["end"]
        anchor_pos = gap["anchor_pose_idx"]

        sequence = get_gap_sequence(residue_rows, chain, start, end)
        if not sequence:
            print(f"Missing sequence not found for gap {chain}:{start}-{end}")
            continue

        inserted_pose_indices = []

        if gap_type == "n_term":
            insert_pos = anchor_pos
            for one_letter in sequence:
                residue_type = rts.get_representative_type_name1(one_letter)
                residue = pyrosetta.rosetta.core.conformation.ResidueFactory.create_residue(residue_type)
                pose.prepend_polymer_residue_before_seqpos(residue, insert_pos, True)
                inserted_pose_indices.append(insert_pos)
                insert_pos += 1
        else:
            insert_pos = anchor_pos
            for one_letter in sequence:
                residue_type = rts.get_representative_type_name1(one_letter)
                residue = pyrosetta.rosetta.core.conformation.ResidueFactory.create_residue(residue_type)
                pose.append_polymer_residue_after_seqpos(residue, insert_pos, True)
                insert_pos += 1
                inserted_pose_indices.append(insert_pos)

        if pose.pdb_info():
            for idx, seqnum in enumerate(range(start, end + 1)):
                pose_pos = inserted_pose_indices[idx]
                pose.pdb_info().set_resinfo(res=pose_pos, chain_id=chain, pdb_res=seqnum)

        for new_pos in inserted_pose_indices:
            rm_lower(pose.conformation(), new_pos)
            rm_upper(pose.conformation(), new_pos)

        start_loop = max(1, min(inserted_pose_indices) - 1)
        end_loop = min(pose.total_residue(), max(inserted_pose_indices) + 1)
        cut_point = max(inserted_pose_indices)

        try:
            loop = pyrosetta.rosetta.protocols.loops.Loop(start_loop, end_loop, cut_point)
            loops = pyrosetta.rosetta.protocols.loops.Loops()
            loops.add_loop(loop)
            lm = pyrosetta.rosetta.protocols.loop_modeler.LoopModeler()
            lm.set_loops(loops)
            lm.enable_centroid_stage()
            lm.enable_fullatom_stage()
            lm.enable_build_stage()
            lm.apply(pose)
        except Exception as err:
            print(f"Loop modeling warning for {chain}:{start}-{end}: {err}")

    return pose


def fix_structure_with_pyrosetta(
    input_path: Path,
    residue_table_path: Path,
    output_pdb: Path,
    preferred_chain: Optional[str] = None,
):
    try:
        import pyrosetta
    except ImportError as exc:
        raise SystemExit(
            "PyRosetta is required. Install it in the same Python environment used to run this script."
        ) from exc

    if not input_path.exists():
        raise FileNotFoundError(f"Input structure file not found: {input_path}")
    if not residue_table_path.exists():
        raise FileNotFoundError(f"Residue table file not found: {residue_table_path}")

    residue_rows = load_residue_table(residue_table_path)
    if residue_rows is None:
        raise ValueError(f"Unable to load residue table from {residue_table_path}")

    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp_handle:
        temp_pdb_path = Path(tmp_handle.name)

    try:
        target_chain_id, retained_metals, _ = preprocess_structure(
            input_path,
            residue_rows,
            temp_pdb_path,
            preferred_chain=preferred_chain,
        )

        pyrosetta.init(extra_options="-mute all")
        pose = pyrosetta.pose_from_pdb(str(temp_pdb_path))

        repaired_pose = insert_missing_residues(pose, residue_rows, target_chain_id=target_chain_id)

        output_pdb.parent.mkdir(parents=True, exist_ok=True)
        repaired_pose.dump_pdb(str(output_pdb))

        if retained_metals:
            append_structural_metals_to_pdb(output_pdb, retained_metals, target_chain_id=target_chain_id)
            print(f"Re-attached {len(retained_metals)} structural metal atom(s) to chain '{target_chain_id}'.")

        print(f"Saved cleaned structure to: {output_pdb}")
    finally:
        if temp_pdb_path.exists():
            temp_pdb_path.unlink(missing_ok=True)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Fix a protein structure using PyRosetta, isolate a single biological chain, and preserve structural metals."
    )
    parser.add_argument("--input", "-i", required=True, help="Input PDB/mmCIF file path.")
    parser.add_argument("--residue-table", "-t", required=True, help="Path to <pdb>_canonical_residues.json.")
    parser.add_argument("--sequence", "-s", required=False, help="Path to canonical FASTA sequence file.")
    parser.add_argument("--output", "-o", required=True, help="Output cleaned PDB file path.")
    parser.add_argument("--chain", "-c", required=False, default=None, help="Optional biological chain ID to isolate.")
    return parser.parse_args()


def main():
    args = parse_args()
    try:
        fix_structure_with_pyrosetta(
            Path(args.input),
            Path(args.residue_table),
            Path(args.output),
            preferred_chain=args.chain,
        )
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()

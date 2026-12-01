"""Unit tests for `scripts/smk/structure_prep/clean_structure.py`.

Verifies:
1. Single biological chain isolation on multi-chain X-ray entries (e.g., 2OUG, 7U5Y).
2. Stripping of crystallographic waters (HOH/WAT) and buffer/crystallization ions (SO4, CL, NA, GOL, etc.).
3. Preservation of structural metal ions (e.g., ZN in 7U5Y, CA, MG, FE) coordinated to the isolated chain,
   while stripping metals bound to discarded symmetry/oligomer chains or floating uncoordinated in solvent.
4. Clean PDB HETATM formatting & appending without colliding with protein C-alpha validation.
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.abspath("scripts/smk/structure_prep"))
import clean_structure as cs


class _FakeAtom:
    def __init__(self, name: str, coord: tuple[float, float, float], element: str, occupancy=1.0, bfactor=20.0):
        self._name = name
        self._coord = coord
        self.element = element
        self._occ = occupancy
        self._bfac = bfactor

    def get_name(self):
        return self._name

    def get_coord(self):
        return self._coord

    def get_occupancy(self):
        return self._occ

    def get_bfactor(self):
        return self._bfac


class _FakeResidue:
    def __init__(self, resname: str, hetflag: str, seqnum: int, atoms: list[_FakeAtom]):
        self.resname = resname
        self.id = (hetflag, seqnum, " ")
        self._atoms = atoms

    def __iter__(self):
        return iter(self._atoms)

    def get_atoms(self):
        return iter(self._atoms)


class _FakeChain:
    def __init__(self, chain_id: str, residues: list[_FakeResidue]):
        self.id = chain_id
        self._residues = residues

    def __iter__(self):
        return iter(self._residues)


class _FakeModel:
    def __init__(self, chains: list[_FakeChain]):
        self.id = 0
        self._chains = chains

    def get_chains(self):
        return iter(self._chains)


def _build_7u5y_like_hexamer():
    """
    Mimics an X-ray homo-oligomer with bound structural Zn2+ per chain (like 7U5Y):
      - Chain A: His10 (NE2 at 0,0,0) + coordinated ZN at (2.1, 0, 0) + HOH at (2.5, 0, 0) + SO4 at (2.8, 0, 0) + CL at (3.0, 0, 0) + distant uncoordinated MG at (15, 0, 0)
      - Chain B: His10 (NE2 at 30,0,0) + Chain B's coordinated ZN at (32.1, 0, 0) + HOH
      - Chain G (separate non-polymer metal chain): structural CA coordinated to Chain A Asp12 (OD1 at 0, 4, 0) at (0, 6.2, 0)
    """
    chain_a = _FakeChain(
        "A",
        [
            _FakeResidue("HIS", " ", 10, [_FakeAtom("CA", (-1.0, 0.0, 0.0), "C"), _FakeAtom("NE2", (0.0, 0.0, 0.0), "N")]),
            _FakeResidue("ASP", " ", 12, [_FakeAtom("CA", (-1.0, 4.0, 0.0), "C"), _FakeAtom("OD1", (0.0, 4.0, 0.0), "O")]),
            _FakeResidue("ZN", "H_ZN", 301, [_FakeAtom("ZN", (2.1, 0.0, 0.0), "ZN")]),
            _FakeResidue("HOH", "W", 401, [_FakeAtom("O", (2.5, 0.0, 0.0), "O")]),
            _FakeResidue("SO4", "H_SO4", 302, [_FakeAtom("S", (2.8, 0.0, 0.0), "S")]),
            _FakeResidue("CL", "H_CL", 303, [_FakeAtom("CL", (3.0, 0.0, 0.0), "CL")]),
            _FakeResidue("GOL", "H_GOL", 304, [_FakeAtom("C1", (2.9, 1.0, 0.0), "C")]),
            _FakeResidue("MG", "H_MG", 305, [_FakeAtom("MG", (15.0, 0.0, 0.0), "MG")]),
        ],
    )
    chain_b = _FakeChain(
        "B",
        [
            _FakeResidue("HIS", " ", 10, [_FakeAtom("CA", (29.0, 0.0, 0.0), "C"), _FakeAtom("NE2", (30.0, 0.0, 0.0), "N")]),
            _FakeResidue("ZN", "H_ZN", 301, [_FakeAtom("ZN", (32.1, 0.0, 0.0), "ZN")]),
            _FakeResidue("HOH", "W", 401, [_FakeAtom("O", (32.5, 0.0, 0.0), "O")]),
        ],
    )
    chain_g = _FakeChain(
        "G",
        [
            _FakeResidue("CA", "H_CA", 501, [_FakeAtom("CA", (0.0, 6.2, 0.0), "CA")]),
        ],
    )
    return _FakeModel([chain_a, chain_b, chain_g])


class TestCleanStructureMetalsAndChainIsolation:
    def test_hetatm_classification(self):
        assert cs.classify_hetatm("HOH", "W") == "water"
        assert cs.classify_hetatm("WAT", "H_WAT") == "water"
        for buf in ("SO4", "PO4", "CL", "NA", "K", "GOL", "EDO", "ACT", "TRS", "EPE", "PEG"):
            assert cs.classify_hetatm(buf, f"H_{buf}") == "buffer_or_solvent"
        for metal in ("ZN", "MG", "CA", "FE", "FE2", "MN", "CU", "CO", "NI", "FES", "SF4"):
            assert cs.classify_hetatm(metal, f"H_{metal}") == "structural_metal"

    def test_select_target_chain_isolates_single_chain(self):
        model = _build_7u5y_like_hexamer()
        assert cs.select_target_chain(model, [{"chainID": "A", "seqnum": 10}]) == "A"
        assert cs.select_target_chain(model, [{"chainID": "A", "seqnum": 10}], preferred_chain="B") == "B"

    def test_retains_chain_a_metals_and_strips_waters_buffers_and_chain_b_metals(self):
        model = _build_7u5y_like_hexamer()
        retained, stats = cs.extract_coordinated_structural_metals(
            model,
            target_chain_id="A",
            target_aa_map={},
        )

        retained_names = sorted(m.resname for m in retained)
        assert retained_names == ["CA", "ZN"]
        assert stats["structural_metals_retained"] == 2
        assert stats["waters_stripped"] == 2
        assert stats["buffer_ions_stripped"] == 3  # SO4, CL, GOL
        assert stats["other_chain_metals_stripped"] == 1  # Chain B's ZN
        assert stats["uncoordinated_metals_stripped"] == 1  # Distant MG at 15 A

    def test_2oug_like_multichain_without_metals_strips_all_waters_and_buffers(self):
        chain_a = _FakeChain(
            "A",
            [
                _FakeResidue("ALA", " ", 1, [_FakeAtom("CA", (0.0, 0.0, 0.0), "C"), _FakeAtom("O", (1.2, 0.0, 0.0), "O")]),
                _FakeResidue("HOH", "W", 201, [_FakeAtom("O", (2.8, 0.0, 0.0), "O")]),
                _FakeResidue("SO4", "H_SO4", 202, [_FakeAtom("S", (3.0, 0.0, 0.0), "S")]),
            ],
        )
        chain_b = _FakeChain(
            "B",
            [
                _FakeResidue("ALA", " ", 1, [_FakeAtom("CA", (20.0, 0.0, 0.0), "C")]),
                _FakeResidue("HOH", "W", 201, [_FakeAtom("O", (22.0, 0.0, 0.0), "O")]),
            ],
        )
        model = _FakeModel([chain_a, chain_b])
        retained, stats = cs.extract_coordinated_structural_metals(model, target_chain_id="A", target_aa_map={})
        assert retained == []
        assert stats["waters_stripped"] == 2
        assert stats["buffer_ions_stripped"] == 1

    def test_append_structural_metals_writes_valid_hetatm_and_preserves_atom_only_seq_check(self, tmp_path):
        pdb_path = tmp_path / "canonical_structure.pdb"
        pdb_path.write_text(
            "ATOM      1  CA  HIS A  10      -1.000   0.000   0.000  1.00 20.00           C\n"
            "ATOM      2  CA  ASP A  12      -1.000   4.000   0.000  1.00 20.00           C\n"
            "END\n"
        )
        metals = [
            cs.RetainedMetalAtom("ZN", "ZN", "A", 301, 2.1, 0.0, 0.0, 1.0, 15.0, "ZN", 2.1),
            cs.RetainedMetalAtom("CA", "CA", "G", 501, 0.0, 6.2, 0.0, 1.0, 18.0, "CA", 2.2),
        ]
        cs.append_structural_metals_to_pdb(pdb_path, metals, target_chain_id="A")

        text = pdb_path.read_text()
        lines = text.splitlines()
        hetatm_lines = [l for l in lines if l.startswith("HETATM")]
        assert len(hetatm_lines) == 2
        assert "ZN" in hetatm_lines[0] and hetatm_lines[0][21] == "A"
        assert "CA" in hetatm_lines[1] and hetatm_lines[1][21] == "A"

        # Verify ATOM-only sequence extraction ignores HETATM Calcium ("CA")
        atom_ca_resnames = [
            l[17:20].strip() for l in lines if l.startswith("ATOM") and l[12:16].strip() == "CA"
        ]
        assert atom_ca_resnames == ["HIS", "ASP"]

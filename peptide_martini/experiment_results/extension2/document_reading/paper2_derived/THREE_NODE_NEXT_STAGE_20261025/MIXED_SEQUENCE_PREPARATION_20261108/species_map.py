"""Index-only preparation for KWW/WKW mixtures; not a production MD reader.

Inputs are per-molecule sequence identities, the existing topology() specs, and
full-system atom labels. Peptides must be the leading contiguous molecule block.
Aromatic site 1/2 follows aromatic residue order along each peptide, not bead ID
across different species. phi_a/phi_b remain the chain-position SC-BB-BB-SC
torsions. No contacts, MD, or scientific statistics are calculated here.
"""
from dataclasses import dataclass
from typing import Mapping, Sequence

ALLOWED = {"KWW", "WKW"}
RESNAMES = {"K": "LYS", "W": "TRP"}


@dataclass(frozen=True)
class MoleculeIndices:
    sequence: str
    offset: int
    atom_count: int
    aromatic_resids: tuple[int, int]
    site_atoms: tuple[tuple[int, ...], tuple[int, ...]]
    backbone_atoms: tuple[int, int, int]
    torsion_atoms: tuple[tuple[int, ...], tuple[int, ...]]


@dataclass(frozen=True)
class SpeciesMap:
    molecules: tuple[MoleculeIndices, ...]
    total_atom_count: int
    peptide_atom_count: int
    target_id: int

    @property
    def selected_atoms(self):
        return tuple(i for mol in self.molecules for site in mol.site_atoms for i in site)


def build_species_map(
    sequences: Sequence[str],
    specs: Mapping[str, dict],
    atom_labels: Sequence[tuple[str, str]],
    *,
    trailing_atom_count: int,
    target_id: int = 0,
) -> SpeciesMap:
    """Validate a leading peptide block and return zero-based global indices.

    atom_labels must describe the actual TPR/GRO atom order, not be manufactured
    from the proposed sequences during real deployment. Labels are (resname,
    beadname). trailing_atom_count is the explicit solvent/ion atom count.
    """
    sequences = tuple(sequences)
    if len(sequences) < 2 or not 0 <= target_id < len(sequences):
        raise ValueError("target_domain")
    if not isinstance(trailing_atom_count, int) or trailing_atom_count < 0:
        raise ValueError("invalid_trailing_atom_count")
    molecules, offset = [], 0
    for sequence in sequences:
        if sequence not in ALLOWED or sequence not in specs:
            raise ValueError("unsupported_or_missing_sequence")
        spec = specs[sequence]
        if spec.get("sequence") != sequence:
            raise ValueError("sequence_spec_identity")
        atoms = spec["atoms"]
        if len(atoms) != 15:
            raise ValueError("unexpected_KWW_WKW_atom_count")
        for rid, letter in enumerate(sequence, 1):
            if {a["resname"] for a in atoms if a["resid"] == rid} != {RESNAMES[letter]}:
                raise ValueError("sequence_residue_identity")
        if {a["resid"] for a in atoms} != {1, 2, 3}:
            raise ValueError("unexpected_residue_layout")

        def one(rid, name):
            ids = [i for i, a in enumerate(atoms) if a["resid"] == rid and a["name"] == name]
            if len(ids) != 1:
                raise ValueError("nonunique_chain_position")
            return ids[0]

        aromatic = tuple(rid for rid, c in enumerate(sequence, 1) if c == "W")
        sites = tuple(tuple(i for i, a in enumerate(atoms)
                            if a["resid"] == rid and a["name"].startswith("SC")) for rid in aromatic)
        if tuple(map(len, sites)) != (5, 5):
            raise ValueError("aromatic_mapping")
        selected = tuple(i for site in sites for i in site)
        if selected != tuple(spec["selected"]) or tuple(spec["counts"]) != (5, 5):
            raise ValueError("frozen_site_mapping_mismatch")
        labels = tuple((a["resname"], a["name"]) for a in atoms)
        if tuple(tuple(x) for x in atom_labels[offset:offset + len(atoms)]) != labels:
            raise ValueError("coordinate_species_order_mismatch")
        bb = tuple(one(rid, "BB") for rid in (1, 2, 3))
        local_torsions = ((one(1, "SC1"), bb[0], bb[1], one(2, "SC1")),
                          (one(2, "SC1"), bb[1], bb[2], one(3, "SC1")))
        molecules.append(MoleculeIndices(
            sequence, offset, len(atoms), aromatic,
            tuple(tuple(offset+i for i in site) for site in sites),
            tuple(offset+i for i in bb),
            tuple(tuple(offset+i for i in tor) for tor in local_torsions),
        ))
        offset += len(atoms)
    if len(atom_labels) != offset + trailing_atom_count:
        raise ValueError("total_atom_layout_mismatch")
    return SpeciesMap(tuple(molecules), len(atom_labels), offset, target_id)


def aromatic_positions(xyz, mapping: SpeciesMap):
    """Return ordered site bead positions suitable for the existing (5,5) kernel.

    This only selects coordinates. Per-molecule whole()/local_observables()
    must still use that molecule's own sequence spec in a production adapter.
    """
    if len(xyz) != mapping.total_atom_count:
        raise ValueError("coordinate_count_mismatch")
    if any(len(row) != 3 for row in xyz):
        raise ValueError("coordinate_shape_mismatch")
    return [xyz[i] for i in mapping.selected_atoms]


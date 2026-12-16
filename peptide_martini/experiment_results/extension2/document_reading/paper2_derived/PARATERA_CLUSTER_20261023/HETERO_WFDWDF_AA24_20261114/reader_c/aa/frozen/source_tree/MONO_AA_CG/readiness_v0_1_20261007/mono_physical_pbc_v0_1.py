"""Cubic physical-box whole-molecule and 26-image gate; no fake-box input.

Deliberately fail closed for triclinic/noncubic boxes: the scoped protocol is
cubic with isotropic c-rescale. Coordinates and lengths are always in nm.
"""
from __future__ import annotations

from collections import deque
from itertools import product
import math
import re


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def cubic_length(box):
    require(len(box) in (3, 9), "box_shape")
    require(all(math.isfinite(v) for v in box), "box_nonfinite")
    require(min(box[:3]) > 0, "box_nonpositive")
    require(max(box[:3]) - min(box[:3]) <= 1e-7, "box_not_cubic")
    require(len(box) == 3 or max(abs(v) for v in box[3:]) <= 1e-12,
            "triclinic_box_not_supported")
    return box[0]


def read_gro(data):
    lines = data.decode("ascii").splitlines()
    require(len(lines) >= 3, "gro_short")
    n = int(lines[1])
    require(n > 0 and len(lines) == n + 3, "gro_line_count")
    atoms = []
    for ordinal, line in enumerate(lines[2:-1], 1):
        require(len(line) >= 44, "gro_atom_short")
        position = [float(line[k:k + 8]) for k in (20, 28, 36)]
        require(all(math.isfinite(v) for v in position), "gro_nonfinite")
        atoms.append({"index": ordinal, "gro_number": int(line[15:20]),
                      "resid": int(line[:5]), "resname": line[5:10].strip(),
                      "name": line[10:15].strip(), "position_nm": position})
    box = [float(v) for v in lines[-1].split()]
    cubic_length(box)
    return atoms, box


def peptide_graph(data):
    """First molecule only, from a topology with explicit peptide atom section."""
    section = None
    atoms, edges = [], set()
    molecules = 0
    for raw in data.decode("utf8").splitlines():
        code = raw.split(";", 1)[0].strip()
        match = re.fullmatch(r"\[\s*(.*?)\s*\]", code)
        if match:
            section = match.group(1).lower().strip()
            if section == "moleculetype":
                molecules += 1
                if molecules == 2:
                    break
            continue
        if not code or code.startswith("#"):
            continue
        fields = code.split()
        if section == "atoms" and molecules == 1:
            require(len(fields) >= 8, "top_atom_short")
            atoms.append({"index": int(fields[0]), "type": fields[1], "resid": int(fields[2]),
                          "resname": fields[3], "name": fields[4],
                          "charge": float(fields[6]), "mass": float(fields[7])})
        elif section in ("bonds", "constraints") and molecules == 1:
            edges.add(tuple(sorted((int(fields[0]), int(fields[1])))))
        elif section and section.startswith("virtual_sites") and molecules == 1:
            # Reader for all-atom qualification must not invent virtual edges.
            require(False, "peptide_virtual_sites_require_separate_bound_graph")
    require([a["index"] for a in atoms] == list(range(1, len(atoms) + 1)),
            "top_atom_indices")
    require(atoms and edges, "peptide_graph_missing")
    return atoms, sorted(edges)


def whole_molecule(coordinates, edges, box, tolerance_nm=1e-7):
    length = cubic_length(box)
    require(coordinates and all(len(p) == 3 and all(math.isfinite(v) for v in p)
                                for p in coordinates), "coordinates_invalid")
    require(math.isfinite(tolerance_nm) and tolerance_nm > 0, "tolerance_invalid")
    n = len(coordinates)
    graph = [[] for _ in coordinates]
    displacements = {}
    for pair in edges:
        require(len(pair) == 2 and all(type(i) is int and 1 <= i <= n for i in pair)
                and pair[0] != pair[1], "graph_edge_invalid")
        i, j = sorted((pair[0] - 1, pair[1] - 1))
        require((i, j) not in displacements, "graph_duplicate_edge")
        delta = []
        for left, right in zip(coordinates[i], coordinates[j]):
            raw = right - left
            wrapped = raw - length * math.floor(raw / length + 0.5)
            require(abs(abs(wrapped) - length / 2) > tolerance_nm,
                    "minimum_image_half_box_ambiguous")
            delta.append(wrapped)
        displacements[i, j] = delta
        graph[i].append(j)
        graph[j].append(i)
    whole = [None] * n
    whole[0] = list(coordinates[0])
    queue = deque([0])
    while queue:
        i = queue.popleft()
        for j in graph[i]:
            d = displacements[min(i, j), max(i, j)]
            if i > j:
                d = [-v for v in d]
            proposed = [a + b for a, b in zip(whole[i], d)]
            if whole[j] is None:
                whole[j] = proposed
                queue.append(j)
            else:
                require(math.dist(whole[j], proposed) <= tolerance_nm,
                        "non_tree_edge_closure_residual")
    require(all(p is not None for p in whole), "molecule_graph_disconnected")
    residual = max(math.dist([whole[j][k] - whole[i][k] for k in range(3)], d)
                   for (i, j), d in displacements.items())
    return whole, residual


def image_gate(coordinates, edges, box, cutoffs_nm, tolerance_nm=1e-7):
    require(set(cutoffs_nm) == {"rlist", "rcoulomb", "rvdw"}, "cutoff_keys")
    require(all(math.isfinite(v) and v > 0 for v in cutoffs_nm.values()),
            "cutoffs_nonpositive_or_nonfinite")
    whole, residual = whole_molecule(coordinates, edges, box, tolerance_nm)
    length = cubic_length(box)
    minimum, witness = math.inf, None
    for image in product((-1, 0, 1), repeat=3):
        if image == (0, 0, 0):
            continue
        shifted = [[p[k] + image[k] * length for k in range(3)] for p in whole]
        for i, left in enumerate(whole, 1):
            for j, right in enumerate(shifted, 1):
                distance = math.dist(left, right)
                if distance < minimum:
                    minimum = distance
                    witness = {"left": i, "right": j, "image": list(image)}
    require(math.isfinite(minimum), "image_distance_nonfinite")
    cutoff = max(cutoffs_nm.values())
    require(minimum > cutoff, "physical_self_image_distance_le_effective_cutoff")
    return {"status": "PHYSICAL_CUBIC_PBC_IMAGE_GATE_PASS", "whole_coordinates_nm": whole,
            "physical_box_nm": list(box), "fake_box_used": False,
            "closure_max_residual_nm": residual, "n_nearest_images": 26,
            "self_image_min_distance_nm": minimum, "witness": witness,
            "effective_cutoffs_nm": cutoffs_nm, "required_strict_min_nm": cutoff}

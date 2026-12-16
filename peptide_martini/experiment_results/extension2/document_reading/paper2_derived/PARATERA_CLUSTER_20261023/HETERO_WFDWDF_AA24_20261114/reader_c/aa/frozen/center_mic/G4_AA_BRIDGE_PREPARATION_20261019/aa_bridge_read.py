"""Whole-projected-site guard derivative of the pinned G4 AA bridge adapter.

Only the final centre separation domain guard changes. All numerical operations,
mapping, residue contacts and frame-level local_d regression remain original.
G4AA_ORIGINAL_ADAPTER must name the unchanged original aa_bridge_read.py.
"""
from __future__ import annotations

from functools import lru_cache
import hashlib
import importlib.util
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ORIGINAL_SHA = 'c98fdd9d5643cd7c131c0ffca945f65db1066be060d778c85b2970d59a387509'
BOOTSTRAP_PINS = {
    'build_inputs.py': 'ab20c49c391756dc47f74ef3e4980b6dedb96aee8a39c72dbf592c37ef0a6456',
    'check_multipeptide_mapping.py': '5b6d13280157433b2f59e75e0772c2062a72c041b328227fa4e0c55e8b624197',
}
CONTRACT = HERE / 'WHOLE_CENTER_GUARD_CONTRACT.json'
CONTRACT_SHA = 'f1043feb1633963b5b56962892ca60098a4c39254445c7a353057bb9b4d463eb'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def _load_original():
    require(digest(CONTRACT) == CONTRACT_SHA, 'derived_guard_contract_changed')
    value = os.environ.get('G4AA_ORIGINAL_ADAPTER')
    require(bool(value), 'G4AA_ORIGINAL_ADAPTER_required')
    path = Path(value).resolve()
    require(path != Path(__file__).resolve() and digest(path) == ORIGINAL_SHA, 'original_adapter_identity')
    for filename, pin in BOOTSTRAP_PINS.items():
        source = path.parent / filename
        require(digest(source) == pin, 'bootstrap_source_changed:' + filename)
        name = source.stem
        if name in sys.modules:
            require(Path(sys.modules[name].__file__).resolve() == source.resolve(), 'conflicting_import:' + name)
    sys.path.insert(0, str(path.parent))
    try:
        spec = importlib.util.spec_from_file_location('g4aa_original_guard_bound', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
    # Original dependency loader checks all source SHA values before any replacement.
    deps = module.dependencies()
    return path, module, deps


ORIGINAL_PATH, original, _deps = _load_original()
_original_site_center_distances = _deps[2].site_center_distances


def site_center_distances_whole(xyz, box, n_molecules, site_counts):
    """Original distance arithmetic, admitted only for whole projected sites.

The first ring reconstruction and MIC distance are intentionally byte-equivalent
operations to the original. The direct means test detects relative image shifts;
strict half-box excludes the ambiguous boundary, while ring guards stay intact.
"""
    n = int(n_molecules); s0, s1 = (int(site_counts[0]), int(site_counts[1])); total = s0 + s1
    xyz = np.asarray(xyz, dtype=float); box = np.asarray(box, dtype=float)
    require(xyz.shape == (n * total, 3), 'site_coordinate_shape')
    require(n > 0 and s0 > 0 and s1 > 0 and box.shape == (3,) and np.isfinite(xyz).all()
            and np.isfinite(box).all() and (box > 0).all(), 'whole_site_input_invalid')
    per = xyz.reshape(n, total, 3)
    centers = np.empty((n, 2, 3), dtype=float)
    for k, (a, b) in enumerate(((0, s0), (s0, total))):
        sites = per[:, a:b, :]
        delta = sites - sites[:, :1, :]
        delta -= box * np.round(delta / box)
        unwrapped = sites[:, :1, :] + delta
        pair_delta = unwrapped[:, :, None, :] - unwrapped[:, None, :, :]
        diameter = np.linalg.norm(pair_delta, axis=-1).max(axis=(1, 2))
        require((diameter < 1.0).all(), 'aromatic_site_group_diameter_ge_1nm')
        require((np.abs(pair_delta) < box / 4).all(), 'aromatic_site_group_not_small_relative_to_box')
        centers[:, k, :] = unwrapped.mean(axis=1)
    displacement = centers[:, 1] - centers[:, 0]
    displacement -= box * np.round(displacement / box)
    distances = np.linalg.norm(displacement, axis=1)
    require((distances < 3.0).all(), 'aromatic_center_distance_ge_3nm')
    direct_displacement = per[:, s0:total, :].mean(axis=1) - per[:, :s0, :].mean(axis=1)
    require((np.abs(direct_displacement - displacement) < 1e-10).all(),
            'whole_center_vector_not_equal_to_MIC')
    require((np.abs(direct_displacement) < box / 2).all(), 'whole_center_at_or_beyond_half_box')
    return distances


# This is a process-local derivative; no original file or source manifest changes.
_deps[2].site_center_distances = site_center_distances_whole
build = original.build
GEOMETRY_FIELDS = original.GEOMETRY_FIELDS
SITE_FIELDS = original.SITE_FIELDS
CHEMICAL_FIELDS = original.CHEMICAL_FIELDS
site_values = original.site_values
sha = original.sha
random_jaccard = original.random_jaccard


@lru_cache(maxsize=1)
def dependencies():
    projection, pbc, frozen, alias, chemical, pins = _deps
    require(frozen.site_center_distances is site_center_distances_whole, 'derived_guard_replaced')
    bootstrap = {str(ORIGINAL_PATH.parent / filename): pin for filename, pin in BOOTSTRAP_PINS.items()}
    pins = {**pins, **bootstrap, str(ORIGINAL_PATH): ORIGINAL_SHA,
            str(Path(__file__).resolve()): digest(__file__), str(CONTRACT): digest(CONTRACT)}
    return projection, pbc, frozen, alias, chemical, pins


class FrameReader(original.FrameReader):
    # Inherit mapped_frame and frame verbatim, including local_d_ne_site_d.
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.source_pins.update(dependencies()[-1])
        self.guard_derivation = {
            'schema': 'g4-aa-whole-center-MIC-guard-v1',
            'original_adapter_sha256': ORIGINAL_SHA,
            'derived_adapter_sha256': digest(__file__),
            'whole_projected_sites_required': True,
            'original_frame_local_distance_regression_retained': True,
        }


sequential_read = original.sequential_read

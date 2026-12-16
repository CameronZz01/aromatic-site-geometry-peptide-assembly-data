"""Future-only, exact M3 graph acceleration; no sealed files are modified.

The expensive old path examines every bead pair of every molecule pair in
Python. A periodic cKDTree now SUPPLIES CANDIDATES ONLY. Its radius is enlarged
slightly so floating-point boundary cases cannot decide a scientific contact.
Every candidate molecule pair is then passed to the unchanged ruler's complete
``_edge_evidence`` function: exact <= cutoff, corrected shifts, ambiguity STOP,
disjoint matching, and deterministic witness all remain that function's work.

The original graph builder's bytecode is executed with a private globals dict
and a filtered _edge_evidence. It still creates the original receipt, ordering,
components and digests. This avoids duplicating its science or changing any
imported module. There remains a cheap O(N_molecules**2) dictionary lookup, but
the costly O(N_molecules**2 * beads**2) Python MIC loops disappear for distant
pairs. Dense graphs may benefit less. This is NOT a new null or authority gate.

API: backend = make_graph_backend(bound_graph_module); use backend's
build_final_aggregation_graph in the future coordinator. To share one decoded
frame across predeclared cutoff branches, call prepare_contact_frame once and
pass that object to each backend's prepare/build methods. Branch modules and
their contracts must already be bound by the caller; this code invents none.
M2 already has a cKDTree contact path and should keep its existing kernel.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from types import FunctionType, SimpleNamespace, ModuleType

import numpy as np
from scipy.spatial import cKDTree


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


@dataclass(frozen=True)
class PreparedContactFrame:
    """Frame-specific cache; no coordinate, mass, or contact decisions stored."""
    frame_digest: str
    maximum_cutoff_nm: float
    molecule_pairs: frozenset
    n_beads: int
    search_radius_nm: float


def prepare_contact_frame(frame, graph_ruler, *, maximum_cutoff_nm=None):
    """Validate with the supplied ruler, then create a conservative neighbour set.

    Coordinates are wrapped orthorhombic nm, exactly as the frozen graph API.
    All supplied sites, including massless virtual sites, enter the tree.
    The cache is tied to the complete graph-frame digest (including offsets).
    """
    box, peptides = graph_ruler._validate_frame(frame)
    cutoff = float(graph_ruler.CUTOFF_NM if maximum_cutoff_nm is None else maximum_cutoff_nm)
    _require(math.isfinite(cutoff) and cutoff > 0 and all(v > 2 * cutoff for v in box),
             'future_candidate_cutoff_or_box_invalid')
    pids = sorted(peptides)
    lengths = np.array([len(peptides[pid]['coords']) for pid in pids], dtype=np.int64)
    coords = np.asarray([xyz for pid in pids for xyz in peptides[pid]['coords']], dtype=np.float64)
    bead_to_molecule = np.repeat(np.arange(len(pids), dtype=np.int64), lengths)
    # A SEARCH guard, not a modified scientific cutoff. In normal 20-nm boxes
    # this is 1e-10 nm; all over-included pairs are rechecked by the old kernel.
    guard = max(1e-10, 64 * np.finfo(np.float64).eps * max(max(box), cutoff))
    radius = float(np.nextafter(cutoff + guard, np.inf))
    pairs = cKDTree(coords, boxsize=np.asarray(box)).query_pairs(radius, eps=0,
                                                               output_type='ndarray')
    if len(pairs):
        molecule_pairs = bead_to_molecule[pairs]
        molecule_pairs = molecule_pairs[molecule_pairs[:, 0] != molecule_pairs[:, 1]]
        molecule_pairs = np.unique(molecule_pairs, axis=0)
        candidates = frozenset((pids[int(i)], pids[int(j)]) for i, j in molecule_pairs)
    else:
        candidates = frozenset()
    return PreparedContactFrame(graph_ruler._digest(frame), cutoff, candidates,
                                len(coords), radius)


def _clone_function(function, namespace):
    copy = FunctionType(function.__code__, namespace, function.__name__,
                        function.__defaults__, function.__closure__)
    copy.__kwdefaults__ = function.__kwdefaults__
    return copy


def build_aggregation_graph(frame, graph_ruler, association_contract_bytes=None, *,
                            prepared=None):
    """Return the original complete graph receipt, without changing the ruler.

    A supplied cache must describe these exact coordinates/offsets and cover
    this branch's cutoff. Mutation or a cache from another frame stops.
    """
    if prepared is None:
        prepared = prepare_contact_frame(frame, graph_ruler)
    _require(isinstance(prepared, PreparedContactFrame), 'future_candidate_cache_type_ne')
    _require(prepared.frame_digest == graph_ruler._digest(frame), 'future_candidate_frame_changed')
    _require(float(graph_ruler.CUTOFF_NM) <= prepared.maximum_cutoff_nm,
             'future_candidate_cutoff_not_covered')
    original_edge = graph_ruler._edge_evidence

    def filtered_edge(a, b, box, cutoff2, u, v):
        if (u, v) not in prepared.molecule_pairs:
            return None
        return original_edge(a, b, box, cutoff2, u, v)

    namespace = dict(graph_ruler.build_aggregation_graph.__globals__)
    namespace['_edge_evidence'] = filtered_edge
    return _clone_function(graph_ruler.build_aggregation_graph, namespace)(
        frame, association_contract_bytes)


def make_graph_backend(graph_ruler):
    """Return a module-like private backend for a FUTURE coordinator only.

    All unchanged graph helpers/constants remain available. The original
    module's attributes and functions are never patched. ``prepared`` is an
    optional keyword-only per-frame cache, so existing call signatures work.
    """
    backend = SimpleNamespace(**vars(graph_ruler))

    def build(frame, association_contract_bytes=None, *, prepared=None):
        return build_aggregation_graph(frame, graph_ruler, association_contract_bytes,
                                       prepared=prepared)

    def final(frame, association_contract_bytes, *, prepared=None):
        graph_ruler._require(association_contract_bytes is not None,
                             'final_graph_requires_contract_bytes')
        receipt = build(frame, association_contract_bytes, prepared=prepared)
        graph_ruler._require(receipt['contract_bound'] is True, 'final_graph_not_contract_bound')
        return receipt

    backend.build_aggregation_graph = build
    backend.build_final_aggregation_graph = final
    backend.prepare_contact_frame = lambda frame, maximum_cutoff_nm=None: prepare_contact_frame(
        frame, graph_ruler, maximum_cutoff_nm=maximum_cutoff_nm)
    backend.optimization = 'periodic_candidate_filter_then_unchanged_exact_edge_kernel'
    return backend


def clone_future_coordinator(coordinator, graph_backend):
    """Wire the backend into an isolated coordinator without monkeypatching.

    All module-owned functions are rebound to ONE private namespace; otherwise
    cloning only the public function would leave its helpers on the old graph.
    The caller invokes the clone's normal public entry, with the same receipt,
    contracts and control-root arguments. No registry, source, shape or null
    check is removed; a missing future-arm binding still stops as before.

    This supplies graph integration, NOT new-arm authorization or a complete
    XTC-to-results runner. The future outer launcher must bind this module's
    bytes as well as the frozen dependencies. Original B1/B2 modules stay intact.
    """
    _require(hasattr(coordinator, 'graph')
             and callable(getattr(graph_backend, 'build_final_aggregation_graph', None)),
             'future_coordinator_or_graph_api_ne')
    original = vars(coordinator)
    clone = ModuleType(coordinator.__name__ + '_future_contacts')
    namespace = vars(clone)
    namespace.update(original)
    namespace['graph'] = graph_backend
    for name, value in original.items():
        if isinstance(value, FunctionType) and value.__globals__ is original:
            namespace[name] = _clone_function(value, namespace)
    namespace['future_optimization'] = graph_backend.optimization
    return clone

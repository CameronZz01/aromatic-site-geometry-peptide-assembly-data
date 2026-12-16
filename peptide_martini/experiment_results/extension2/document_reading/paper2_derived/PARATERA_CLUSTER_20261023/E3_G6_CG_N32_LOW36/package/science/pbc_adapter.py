"""N32 molecular-domain adapter, retaining the frozen contact/statistical kernels."""
import numpy as np
import frozen_math as F

HALF_BOX_MARGIN_NM = 1e-6
CLOSURE_TOL_NM = 1e-8

def _box(box):
    box = np.asarray(box, dtype=float)
    F.require(box.shape == (3,) and np.isfinite(box).all() and (box > 1.2).all(), 'orthorhombic_positive_contact_box')
    return box

def _mic(delta, box, label):
    delta = np.asarray(delta, dtype=float)
    F.require(np.isfinite(delta).all(), label + '_nonfinite')
    delta = delta - box * np.round(delta / box)
    F.require((np.abs(delta) < box / 2 - HALF_BOX_MARGIN_NM).all(), label + '_half_box_ambiguous')
    return delta

def whole_checked(xyz, box, edges):
    """Unwrap all bonded/constraint/virtual-constructor edges and verify every cycle."""
    box = _box(box)
    xyz = np.asarray(xyz, dtype=float)
    F.require(xyz.ndim == 2 and xyz.shape[1] == 3 and np.isfinite(xyz).all(), 'whole_coordinate_shape')
    graph = [set() for _ in xyz]
    for i, j in edges:
        F.require(0 <= i < len(xyz) and 0 <= j < len(xyz) and i != j, 'molecular_edge_domain')
        graph[i].add(j); graph[j].add(i)
    out = np.empty_like(xyz); out[0] = xyz[0]
    seen = {0}; queue = [0]
    for i in queue:
        for j in sorted(graph[i]):
            delta = _mic(xyz[j] - xyz[i], box, 'molecular_edge')
            if j not in seen:
                out[j] = out[i] + delta; seen.add(j); queue.append(j)
    F.require(len(seen) == len(xyz), 'molecular_graph_disconnected')
    for i, j in edges:
        expected = _mic(xyz[j] - xyz[i], box, 'molecular_edge')
        F.require(np.max(np.abs(out[j] - out[i] - expected)) < CLOSURE_TOL_NM, 'molecular_unwrap_cycle_inconsistent')
    return out

def site_centers(xyz, box, n_molecules, site_counts):
    """Exactly the existing ring unwrapping/mean, preserving both ring-domain checks."""
    box = _box(box)
    n = int(n_molecules); s0, s1 = map(int, site_counts); total = s0 + s1
    xyz = np.asarray(xyz, dtype=float)
    F.require(xyz.shape == (n * total, 3) and np.isfinite(xyz).all(), 'site_coordinate_shape')
    per = xyz.reshape(n, total, 3); centers = np.empty((n, 2, 3), dtype=float)
    for k, (a, b) in enumerate(((0, s0), (s0, total))):
        sites = per[:, a:b, :]
        delta = sites - sites[:, :1, :]
        delta -= box * np.round(delta / box)
        unwrapped = sites[:, :1, :] + delta
        pair_delta = unwrapped[:, :, None, :] - unwrapped[:, None, :, :]
        diameter = np.linalg.norm(pair_delta, axis=-1).max(axis=(1, 2))
        F.require((diameter < 1.0).all(), 'aromatic_site_group_diameter_ge_1nm')
        F.require((np.abs(pair_delta) < box / 4).all(), 'aromatic_site_group_not_small_relative_to_box')
        centers[:, k, :] = unwrapped.mean(axis=1)
    return centers

def site_center_distances(xyz, box, n_molecules, site_counts):
    box = _box(box)
    centers = site_centers(xyz, box, n_molecules, site_counts)
    displacement = _mic(centers[:, 1] - centers[:, 0], box, 'aromatic_center')
    distances = np.linalg.norm(displacement, axis=1)
    F.require((distances < 3.0).all(), 'aromatic_center_distance_ge_3nm')
    return distances

def chain_site_consistency(xyz, box, atoms, edges, select, counts):
    box = _box(box); n = 32; bpp = len(atoms)
    xyz = np.asarray(xyz[:n*bpp], dtype=float).reshape(n, bpp, 3)
    selected = xyz[:, select, :].reshape(n*sum(counts), 3)
    centers = site_centers(selected, box, n, counts)
    center_mic = _mic(centers[:, 1] - centers[:, 0], box, 'aromatic_center')
    max_residual = 0.0
    for i in range(n):
        whole = whole_checked(xyz[i], box, edges)
        one = whole[select[:counts[0]]].mean(axis=0)
        two = whole[select[counts[0]:]].mean(axis=0)
        residual = float(np.max(np.abs((two - one) - center_mic[i])))
        F.require(residual < CLOSURE_TOL_NM, 'whole_chain_center_vector_ne_unique_MIC')
        max_residual = max(max_residual, residual)
    return {'max_center_vector_residual_nm': max_residual,
            'max_abs_center_component_nm': float(np.max(np.abs(center_mic))),
            'minimum_half_box_margin_nm': float(np.min(box / 2 - np.abs(center_mic)))}

def install(reader):
    """Adapt only the geometric domain; frozen source files remain byte-identical."""
    old_frame = reader.frame
    F.site_center_distances = site_center_distances
    reader.site_center_distances = site_center_distances
    reader.whole = whole_checked
    def checked_frame(xyz, box, atoms, edges, virtual, select, counts):
        chain_site_consistency(xyz, box, atoms, edges, select, counts)
        return old_frame(xyz, box, atoms, edges, virtual, select, counts)
    reader.frame = checked_frame
    return reader

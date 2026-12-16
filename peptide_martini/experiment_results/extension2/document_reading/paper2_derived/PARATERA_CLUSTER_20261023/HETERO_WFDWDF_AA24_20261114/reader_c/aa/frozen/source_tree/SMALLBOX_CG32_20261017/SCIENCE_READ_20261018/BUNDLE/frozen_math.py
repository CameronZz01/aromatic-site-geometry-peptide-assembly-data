import math
from numbers import Integral
import numpy as np
from scipy.spatial import cKDTree
COUNT_FIELDS=("site1_partner_count_sum","site2_partner_count_sum","site_shared_partner_count_sum","site_partner_incidence_sum","aromatic_partner_count_sum","aromatic_residue_contact_count_sum")
def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def site_layout(n_molecules, site_counts):
    s0, s1 = (int(site_counts[0]), int(site_counts[1]))
    require(s0 >= 1 and s1 >= 1, "site_counts_invalid")
    total = s0 + s1
    mol = np.repeat(np.arange(int(n_molecules)), total)
    slot = np.tile(np.array([0] * s0 + [1] * s1, dtype=np.int64), int(n_molecules))
    return mol, slot, total

def site_center_distances(xyz, box, n_molecules, site_counts):
    """Distance between the two aromatic residues' equal-weight site centres within each peptide."""
    n = int(n_molecules); s0, s1 = (int(site_counts[0]), int(site_counts[1])); total = s0 + s1
    xyz = np.asarray(xyz, dtype=float); box = np.asarray(box, dtype=float)
    require(xyz.shape == (n * total, 3), "site_coordinate_shape")
    per = xyz.reshape(n, total, 3)
    centers = np.empty((n, 2, 3), dtype=float)
    for k, (a, b) in enumerate(((0, s0), (s0, total))):
        sites = per[:, a:b, :]
        delta = sites - sites[:, :1, :]
        delta -= box * np.round(delta / box)
        unwrapped = sites[:, :1, :] + delta
        pair_delta = unwrapped[:, :, None, :] - unwrapped[:, None, :, :]
        diameter = np.linalg.norm(pair_delta, axis=-1).max(axis=(1, 2))
        require((diameter < 1.0).all(), "aromatic_site_group_diameter_ge_1nm")
        require((np.abs(pair_delta) < box / 4).all(), "aromatic_site_group_not_small_relative_to_box")
        centers[:, k, :] = unwrapped.mean(axis=1)
    displacement = centers[:, 1] - centers[:, 0]
    displacement -= box * np.round(displacement / box)
    distances = np.linalg.norm(displacement, axis=1)
    require((distances < 3.0).all(), "aromatic_center_distance_ge_3nm")
    require((np.abs(displacement) < box / 4).all(), "aromatic_center_not_small_relative_to_box")
    return distances

def compute_sites_frame(xyz_nm, box_lengths_nm, n_molecules, site_counts, cutoff_nm=0.600):
    xyz = np.asarray(xyz_nm, dtype=float); box = np.asarray(box_lengths_nm, dtype=float); n = int(n_molecules)
    mol, slot, total = site_layout(n, site_counts)
    require(n > 0 and box.shape == (3,) and np.isfinite(box).all() and (box > 2 * cutoff_nm).all() and cutoff_nm == 0.600,
            "box_N_or_cutoff_invalid")
    require(xyz.shape == (n * total, 3) and np.isfinite(xyz).all(), "coordinate_shape_or_finite")
    distances = site_center_distances(xyz, box, n, site_counts)
    wrapped = np.mod(xyz, box)
    bead_pairs = cKDTree(wrapped, boxsize=box).query_pairs(r=float(cutoff_nm), output_type="ndarray")
    residue_pairs = np.empty((0, 2), dtype=np.int64)
    if len(bead_pairs):
        left, right = bead_pairs.T
        cross = mol[left] != mol[right]
        left, right = left[cross], right[cross]
        delta = wrapped[right] - wrapped[left]
        delta -= box * np.round(delta / box)
        inside = np.linalg.norm(delta, axis=1) <= cutoff_nm
        rid_left = 2 * mol[left[inside]] + slot[left[inside]]
        rid_right = 2 * mol[right[inside]] + slot[right[inside]]
        low, high = np.minimum(rid_left, rid_right), np.maximum(rid_left, rid_right)
        keys = np.unique(low * (2 * n) + high)
        residue_pairs = np.column_stack((keys // (2 * n), keys % (2 * n)))
    r = len(residue_pairs); m = 0
    union_count = np.zeros(n, dtype=np.int64); intersection_count = np.zeros(n, dtype=np.int64)
    if r:
        ru, rv = residue_pairs.T
        mu, mv = ru // 2, rv // 2
        m = len(np.unique(np.minimum(mu, mv) * n + np.maximum(mu, mv)))
        directed = np.unique(np.concatenate((ru * n + mv, rv * n + mu)))
        source_residue, partner = directed // n, directed % n
        peptide_partner = (source_residue // 2) * n + partner
        unions, multiplicity = np.unique(peptide_partner, return_counts=True)
        require((multiplicity <= 2).all(), "partner_set_deduplication_failed")
        union_count = np.bincount(unions // n, minlength=n)
        intersection_count = np.bincount((unions // n)[multiplicity == 2], minlength=n)
    require(int(union_count.sum()) == 2 * m, "partner_union_degree_ne_pair_count")
    covered = union_count > 0; coverage = int(covered.sum())
    overlap = intersection_count[covered] / union_count[covered]
    return {"n_molecules": n, "site_counts": [int(site_counts[0]), int(site_counts[1])],
            "residue_pair_count": int(r), "residue_contact_degree_all_peptides": 2 * r / n,
            "molecule_pair_count": int(m), "aromatic_partner_degree_all_peptides": 2 * m / n,
            "O_covered_peptides": coverage, "O_coverage_fraction": coverage / n,
            "O_mean_covered_peptides": float(np.mean(overlap)) if coverage else None,
            "no_aromatic_partner_fraction": (n - coverage) / n,
            "distance_mean_nm": float(np.mean(distances)), "distance_median_nm": float(np.median(distances)),
            "distance_p10_nm": float(np.quantile(distances, .1)), "distance_p90_nm": float(np.quantile(distances, .9))}

def site_partner_sets_with_residue_keys(xyz, box, n, site_counts, cutoff=0.600):
    # the frozen kernel's contact test (compute_sites_frame), unchanged: wrapped periodic cKDTree pairs <= cutoff, cross-peptide
    # only, MIC re-check <= cutoff, deduplicated to residue pairs; here kept as per-residue partner-peptide sets and peptide pairs
    mol,slot,total=site_layout(n,site_counts)
    wrapped=np.mod(xyz,box); keys=np.empty(0,dtype=np.int64)
    bead_pairs=cKDTree(wrapped,boxsize=box).query_pairs(r=float(cutoff),output_type="ndarray")
    if len(bead_pairs):
        left,right=bead_pairs.T; cross=mol[left]!=mol[right]; left,right=left[cross],right[cross]
        delta=wrapped[right]-wrapped[left]; delta-=box*np.round(delta/box); inside=np.linalg.norm(delta,axis=1)<=cutoff
        rl=2*mol[left[inside]]+slot[left[inside]]; rr=2*mol[right[inside]]+slot[right[inside]]
        keys=np.unique(np.minimum(rl,rr)*(2*n)+np.maximum(rl,rr))
    partners=[(set(),set()) for _ in range(n)]; E_A=set()
    for k in keys.tolist():
        ru,rv=divmod(k,2*n); mu,su=divmod(ru,2); mv,sv=divmod(rv,2)
        partners[mu][su].add(mv); partners[mv][sv].add(mu); E_A.add((min(mu,mv),max(mu,mv)))
    return len(keys),E_A,partners,keys

def check(condition, reason):
    if not condition:
        raise ValueError(reason)

def partner_counts_from_residue_keys(n, residue_keys):
    check(type(n) is int and n > 0, "N_invalid")
    raw_keys = list(residue_keys)
    check(all(isinstance(k, Integral) and not isinstance(k, bool) for k in raw_keys), "residue_key_not_integer")
    keys = [int(k) for k in raw_keys]
    check(keys == sorted(set(keys)), "residue_keys_not_sorted_unique")
    partners = [(set(), set()) for _ in range(n)]
    a = [0] * n
    edges = set()
    for key in keys:
        ru, rv = divmod(key, 2*n)
        check(0 <= ru < rv < 2*n, "residue_pair_orientation_or_range")
        p, s = divmod(ru, 2)
        q, t = divmod(rv, 2)
        check(p != q, "self_peptide_contact")
        partners[p][s].add(q)
        partners[q][t].add(p)
        a[p] += 1
        a[q] += 1
        edges.add((p, q))
    per = []
    for peptide, (first, second) in enumerate(partners):
        n1, n2 = len(first), len(second)
        shared, union = len(first & second), len(first | second)
        incidence = n1+n2
        check(union == n1+n2-shared, "peptide_union_identity")
        check(a[peptide]-union == a[peptide]-incidence+shared, "peptide_contact_identity")
        check(a[peptide] >= incidence >= union, "peptide_ordering_violation")
        per.append((n1, n2, shared, incidence, union, a[peptide]))
    sums = [sum(row[k] for row in per) for k in range(6)]
    check(sums[4] == 2*len(edges), "sum_U_ne_2M")
    check(sums[5] == 2*len(keys), "sum_A_ne_2R")
    out = dict(zip(COUNT_FIELDS, sums))
    out.update(n_molecules=n, peptides_with_aromatic_partner=sum(row[4] > 0 for row in per),
               peptides_site1_positive=sum(row[0] > 0 for row in per),
               peptides_site2_positive=sum(row[1] > 0 for row in per),
               peptides_both_sites_positive=sum(row[0] > 0 and row[1] > 0 for row in per),
               union_identity_residual_sum=sums[4]-sums[0]-sums[1]+sums[2],
               contact_identity_residual_sum=sums[5]-sums[4]-(sums[5]-sums[3])-sums[2],
               identity_residual_max_per_peptide=0, ordering_violation_count=0)
    # Private operands never appear in the new exported frame. They support the
    # original NumPy O arithmetic order in the payload, rather than a new mean.
    return out, partners, len(keys), edges

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

def torsion(points):
    p0, p1, p2, p3 = points
    b0 = [a - b for a, b in zip(p0, p1)]
    b1 = [b - a for a, b in zip(p1, p2)]
    b2 = [b - a for a, b in zip(p2, p3)]
    norm = math.sqrt(dot(b1, b1))
    require(norm > 1e-12, "torsion_middle_bond_degenerate")
    unit = [v / norm for v in b1]
    v = [a - dot(b0, unit) * b for a, b in zip(b0, unit)]
    w = [a - dot(b2, unit) * b for a, b in zip(b2, unit)]
    require(dot(v, v) > 1e-24 and dot(w, w) > 1e-24, "torsion_plane_degenerate")
    return math.degrees(math.atan2(dot(cross(unit, v), w), dot(v, w)))

def local_observables(mapping):
    beads = mapping["beads"]
    def one(resid, name):
        matches = [b["evaluated_position_nm"] for b in beads if b["resid"] == resid and b["name"] == name]
        require(len(matches) == 1, "CG_site_not_unique")
        return matches[0]
    aromatic = sorted({b["resid"] for b in beads if b["resname"] in ("PHE", "TRP")})
    centers = []
    for resid in aromatic:
        sites = [b["evaluated_position_nm"] for b in beads if b["resid"] == resid and b["name"].startswith("SC")]
        centers.append([sum(point[dim] for point in sites) / len(sites) for dim in range(3)])
    require(len(centers) == 2, "aromatic_pair_count")
    bb = [one(resid, "BB") for resid in (1, 2, 3)]
    u, v = ([a - b for a, b in zip(bb[0], bb[1])], [a - b for a, b in zip(bb[2], bb[1])])
    denominator = math.sqrt(dot(u, u) * dot(v, v))
    require(denominator > 1e-24, "BB_angle_degenerate")
    angle = math.degrees(math.acos(max(-1., min(1., dot(u, v) / denominator))))
    return {"d": math.dist(*centers), "phi_a": torsion([one(1, "SC1"), *bb[:2], one(2, "SC1")]),
            "phi_b": torsion([one(2, "SC1"), *bb[1:], one(3, "SC1")]), "theta_BBB": angle}


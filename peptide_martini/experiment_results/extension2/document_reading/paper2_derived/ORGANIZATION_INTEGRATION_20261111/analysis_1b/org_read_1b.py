#!/usr/bin/env python3
"""1b read program: connectivity organisation, graph-definition sensitivity, cross-component pre-contacts and their successors, local readings and conformation.

Definitions are in the pre-read note READ_NOTE_1B (v4; section numbers refer to that note). Uses only the standard library and numpy.

  Regression (the only thing allowed on the real arrays before locking; only reproduces signed-off values and the internal self-consistency of the arrays, produces no new reading of any kind):
      python3 -I -B org_read_1b.py --regress-only --arrays DIR [DIR ...] [--early DIR ...]
                                   [--collation EVAL_COLLATION.json] [--report FILE]
  Full read (requires a lock that matches the sha of the pre-read note and of this program; otherwise exits before loading any array, exit code 3):
      python3 -I -B org_read_1b.py --lock READ_NOTE_1B_LOCK.json --arrays DIR [DIR ...] [--early DIR ...] --out OUTDIR
  Regenerate the human-readable results page from existing results:
      python3 -I -B org_read_1b.py --render OUTDIR

Input is the arrays written by org_arrays_extract.py / org_arrays_early.py / org_arrays_g6.py (one .npz and a .json of the same name per run).
The unit is the run; the arms of one sequence are paired by common start (common_id). No significance test is done and no effect threshold is set.

The expected runs are a fixed set of 36 (EXPECTED_RUNS). A run outside the list, a run whose identity does not match the list, and the same run or the same comparison identity appearing twice
are all refused before any array is read. A run on the list with missing arrays or with arrays of unacceptable status keeps its row in every table with its status stated; rows are not silently dropped.
"""
import argparse
import datetime
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True

SCHEMA = 'p2-org-read-1b-v1'
LOCK_SCHEMA = 'p2-read-note-1b-lock-v1'
EXIT_NO_LOCK = 3
N_BOX = 600                                   # component size bins are fixed for 600 peptides per box (section 4)
GRID_FRAMES = 350                             # 1 ns grid: 0.5, 1.5, ..., 349.5 ns
FINE_FRAMES = 501                             # fine grid: 0, 0.1, ..., 50.0 ns
BLOCKS = (('E0', 0, 50),) + tuple(('B%d' % k, 50 * k, 50 * k + 50) for k in range(1, 7))
BLOCK_NAMES = tuple(b[0] for b in BLOCKS)
MAIN, COMPANION = (50, 350), (0, 300)
SIZE_BINS = ((1, 1), (2, 9), (10, 59), (60, 299), (300, N_BOX))
SIZE_LABELS = ('1', '2-9', '10-59', '60-299', 'ge300')
NEAR_UPPER_BOUND = 0.95                       # labelling line for "near the upper bound", used only for labelling (section 5)
CLASSES = ('E1', 'DUAL', 'TWO_BY_TWO', 'E3', 'E4')
CLASS_ZH = {'E1': 'one edge', 'DUAL': 'strict dual', 'TWO_BY_TWO': 'two-by-two', 'E3': 'three-edge', 'E4': 'four-edge'}
CLASS_MASKS = {'E1': (1, 2, 4, 8), 'DUAL': (3, 12, 5, 10), 'TWO_BY_TWO': (6, 9), 'E3': (7, 11, 13, 14), 'E4': (15,)}
CLASS_OF_MASK = np.full(16, -1, dtype=np.int64)
for _i, _c in enumerate(CLASSES):
    CLASS_OF_MASK[list(CLASS_MASKS[_c])] = _i
OUTCOMES = ('DIRECT_EDGE', 'SAME_COMPONENT', 'SEPARATE_CONTACT_KEPT', 'SEPARATE_CONTACT_LOST')
OUTCOME_ZH = {'DIRECT_EDGE': 'direct link formed', 'SAME_COMPONENT': 'entered the same component via other links',
              'SEPARATE_CONTACT_KEPT': 'pre-contact kept', 'SEPARATE_CONTACT_LOST': 'contact not kept at the later endpoint'}
SUPPORT = 1000                                # reporting line (sections 6.1, 7), counted per run
D_BINS, PHI_BINS = 300, 72                    # d: 0.01 nm × 300; dihedral: 5° × 72
PARTNER_CAP = 40                              # partner-count histogram 0..39, plus one bin for ≥40
DISPLAY_NS = (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0, 40.0, 50.0)
FAMILY = {'KWW': 'G4', 'WKW': 'G4', 'WFD': 'G6', 'WDF': 'G6'}
ARMS = ('A', 'H', 'HPRIME', 'OFF')
# fixed expected list (sections 1, 11): (sequence, tag in the start name, arms); three common starts per arm. run name = common start_arm.
EXPECTED_SEQUENCES = (('KWW', 'slo', ('A', 'H', 'HPRIME', 'OFF')), ('WKW', 'slo', ('A', 'OFF')),
                      ('WFD', 'r', ('A', 'H', 'HPRIME', 'OFF')), ('WDF', 'r', ('A', 'OFF')))
START_NUMBERS = (1, 2, 3)
START_TAG = {seq: tag for seq, tag, _ in EXPECTED_SEQUENCES}
EXPECTED_RUNS = {'%s_%s%d_%s' % (seq, tag, k, arm): {'family': FAMILY[seq], 'sequence': seq, 'arm': arm, 'common_id': '%s_%s%d' % (seq, tag, k)}
                 for seq, tag, arms in EXPECTED_SEQUENCES for arm in arms for k in START_NUMBERS}
EXPECTED_CONTRASTS = tuple((seq, arm) for seq, _, arms in EXPECTED_SEQUENCES for arm in arms if arm != 'A')     # eight: the arm versus A of the same sequence
POOL_CLASSES = ('E1', 'DUAL')                 # the two classes that can enter the pool by definition (section 6.1); the other three classes serve only as a consistency diagnostic
GOOD_GRID, GOOD_FINE = ('REGRESSION_EXACT', 'CACHE_EXACT'), ('OVERLAP_EXACT',)
COARSE = ('both_identical', 'both_partial', 'both_disjoint', 'one_site', 'no_site')
COARSE_ZH = {'both_identical': 'same partner set at both sites', 'both_partial': 'partial overlap', 'both_disjoint': 'fully disjoint',
             'one_site': 'only one site has partners', 'no_site': 'neither site has partners'}
POOL_GRIDS = ('lag1ns_grid1ns', 'lag1ns_fine', 'lag100ps_fine')
POOL_ZH = {'lag1ns_grid1ns': '1 ns grid, 1 ns lag (primary reading)', 'lag1ns_fine': 'fine grid, 1 ns lag (sensitivity)',
           'lag100ps_fine': 'fine grid, 100 ps lag'}
POOL_CELLS = {'lag1ns_grid1ns': BLOCK_NAMES + ('MAIN',), 'lag1ns_fine': ('S0', 'S1', 'S2', 'S3', 'S4', 'ALL'),
              'lag100ps_fine': ('S0', 'S1', 'S2', 'S3', 'S4', 'ALL')}
POOL_WINDOWS = {'lag1ns_grid1ns': ('E0', 'MAIN'), 'lag1ns_fine': ('ALL',), 'lag100ps_fine': ('ALL',)}     # the "run windows" of section 6.1


def expected_starts(sequence):
    return ['%s_%s%d' % (sequence, START_TAG[sequence], k) for k in START_NUMBERS]


def run_name(start, arm):
    return '%s_%s' % (start, arm)


def need(ok, message):
    if not ok:
        raise RuntimeError(message)


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as fh:
        for block in iter(lambda: fh.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


# ------------------------------------------------------------------ basic operations (all can be checked by hand on small systems)

def fold_keys(keys, n):
    """aromatic residue contact keys -> unordered molecule pairs and their four-bit layout masks.

    key = low residue index * (2n) + high residue index, residue index = 2 * peptide index + site index. Contacts are only between different peptides, so the peptide index on the low side is always the smaller one.
    pair index = a * n + b (a < b); mask: a1-b1 = 1, a1-b2 = 2, a2-b1 = 4, a2-b2 = 8.
    Returns (pair indices, ascending and deduplicated, corresponding masks).
    """
    keys = np.asarray(keys, dtype=np.int64)
    if keys.size == 0:
        return np.empty(0, np.int64), np.empty(0, np.uint8)
    ru, rv = keys // (2 * n), keys % (2 * n)
    a, sa, b, sb = ru // 2, ru % 2, rv // 2, rv % 2
    need(bool((a < b).all()) and bool((b < n).all()), 'residue_key_not_cross_peptide_low_high')
    ids, inverse = np.unique(a * n + b, return_inverse=True)
    masks = np.zeros(len(ids), dtype=np.uint8)
    np.bitwise_or.at(masks, inverse.ravel(), (1 << (2 * sa + sb)).astype(np.uint8))
    return ids, masks


def components(n, u, v):
    """Connected components of an undirected graph. Returns, for each node, the smallest node index of its component."""
    lab = np.arange(n, dtype=np.int64)
    u, v = np.asarray(u, dtype=np.int64), np.asarray(v, dtype=np.int64)
    if u.size == 0:
        return lab
    while True:
        low = np.minimum(lab[u], lab[v])
        new = lab.copy()
        np.minimum.at(new, u, low)
        np.minimum.at(new, v, low)
        while True:                                # pointer jumping
            nxt = new[new]
            if np.array_equal(nxt, new):
                break
            new = nxt
        if np.array_equal(new, lab):
            return lab
        lab = new


def component_sizes(lab):
    """Number of molecules in each component, descending."""
    sizes = np.bincount(lab, minlength=len(lab))
    return np.sort(sizes[sizes > 0])[::-1]


def size_bin_counts(sizes):
    """Number of molecules in each size bin (singleton components counted in the first bin)."""
    sizes = np.asarray(sizes, dtype=np.int64)
    return np.array([int(sizes[(sizes >= lo) & (sizes <= hi)].sum()) for lo, hi in SIZE_BINS], dtype=np.int64)


def second_largest(sizes):
    sizes = np.sort(np.asarray(sizes, dtype=np.int64))[::-1]
    return int(sizes[1]) if len(sizes) > 1 else 0


def site_counts_from_keys(keys, n):
    """Rebuilds, from the aromatic residue contact keys, each peptide's (site 0 partner count, site 1 partner count, shared partner count). Written the same way as the signed-off site kernel."""
    keys = np.asarray(keys, dtype=np.int64)
    if keys.size == 0:
        z = np.zeros(n, dtype=np.int64)
        return z, z.copy(), z.copy()
    ru, rv = keys // (2 * n), keys % (2 * n)
    directed = np.unique(np.concatenate((ru * n + rv // 2, rv * n + ru // 2)))      # (own residue, other peptide)
    source, partner = directed // n, directed % n
    per_site = np.bincount(source, minlength=2 * n)
    pairs, multiplicity = np.unique((source // 2) * n + partner, return_counts=True)
    shared = np.bincount((pairs // n)[multiplicity == 2], minlength=n)
    return per_site[0::2].astype(np.int64), per_site[1::2].astype(np.int64), shared.astype(np.int64)


def coarse_counts(n0, n1, ns):
    """Peptide counts of the five coarse layout classes (summed along the last axis). Order as in COARSE."""
    n0, n1, ns = (np.asarray(x, dtype=np.int64) for x in (n0, n1, ns))
    both = (n0 > 0) & (n1 > 0)
    identical = both & (ns == n0) & (ns == n1)
    disjoint = both & (ns == 0)
    partial = both & ~identical & ~disjoint
    one = (n0 > 0) ^ (n1 > 0)
    none = (n0 == 0) & (n1 == 0)
    return tuple(x.sum(axis=-1) for x in (identical, partial, disjoint, one, none))


def first_sampled_spanning(fine_t_ps, fine_p, grid_t_ps, grid_p):
    """First grid point sampled as spanning (section 4, item 2). When a fine grid exists the union is used: all fine-grid points, followed by the later points of the 1 ns grid.

    This is a sampled observation. Between any two adjacent grid points there may be brief spanning that was not sampled, so the two times given here
    (the first grid point sampled as spanning, and the last grid point before it not sampled as spanning) do not bound the true time of first occurrence.
    """
    grid_t_ps, grid_p = np.asarray(grid_t_ps, dtype=np.float64), np.asarray(grid_p)
    if fine_t_ps is None:
        t, p, union = grid_t_ps, grid_p, False
    else:
        fine_t_ps, fine_p = np.asarray(fine_t_ps, dtype=np.float64), np.asarray(fine_p)
        later = grid_t_ps > fine_t_ps[-1]
        t, p, union = np.concatenate((fine_t_ps, grid_t_ps[later])), np.concatenate((fine_p, grid_p[later])), True
    need(bool((np.diff(t) > 0).all()), 'union_grid_not_increasing')
    out = {'union_grid': union, 'grid_points': int(len(t)), 'first_grid_point_ns': float(t[0] / 1000),
           'last_grid_point_ns': float(t[-1] / 1000), 'first_sampled_spanning_point_ns': None,
           'last_sampled_nonspanning_point_before_ns': None, 'sampling_step_there_ns': None}
    hit = np.flatnonzero(p > 0)
    if hit.size == 0:
        out['status'] = 'NOT_SAMPLED'
    elif hit[0] == 0:
        out['status'] = 'SPANNING_AT_0PS' if t[0] == 0 else 'SPANNING_AT_FIRST_AVAILABLE_POINT'
        out['first_sampled_spanning_point_ns'] = float(t[0] / 1000)
    else:
        i = int(hit[0])                            # first spanning grid point; by definition none of the grid points before it was sampled as spanning
        out.update(status='SAMPLED', first_sampled_spanning_point_ns=float(t[i] / 1000),
                   last_sampled_nonspanning_point_before_ns=float(t[i - 1] / 1000),
                   sampling_step_there_ns=float(round((t[i] - t[i - 1]) / 1000, 6)))
    return out


def direction(deltas):
    """Three same-start differences all positive -> 1; all negative -> -1; otherwise -> 0."""
    if all(d > 0 for d in deltas):
        return 1
    if all(d < 0 for d in deltas):
        return -1
    return 0


def classify_block(q_arm, q_a, a_arm, a_a):
    """Per-block classification of section 5. Each of the four arguments holds the block means in the three start slots (qualified graph: this arm, A arm; aromatic graph: this arm, A arm); a missing start is None.

    Order: first check whether the starts are complete; if complete, check whether near the upper bound; classify only if neither. "Incomplete starts" and "near the upper bound" are two different states:
    with incomplete starts the upper bound is not assessed and no direction is judged; only the differences of the available starts are listed. For blocks near the upper bound the raw values and differences are still listed; they just do not enter the two-graph direction classification.
    """
    lists = [list(x) for x in (q_arm, q_a, a_arm, a_a)]

    def deltas(x, y):
        return [None if (i >= len(x) or i >= len(y) or x[i] is None or y[i] is None) else float(x[i] - y[i]) for i in range(max(len(x), len(y)))]
    dq, da = deltas(lists[0], lists[1]), deltas(lists[2], lists[3])
    if not all(len(x) == 3 and all(v is not None for v in x) for x in lists):
        return {'category': 'INCOMPLETE_STARTS', 'delta_qualified': dq, 'delta_aromatic': da, 'direction_qualified': None,
                'direction_aromatic': None, 'near_upper_bound_qualified': None, 'near_upper_bound_aromatic': None}
    near_q, near_a = min(lists[0] + lists[1]) >= NEAR_UPPER_BOUND, min(lists[2] + lists[3]) >= NEAR_UPPER_BOUND
    dir_q, dir_a = direction(dq), direction(da)
    if near_q or near_a:
        category = 'NEAR_UPPER_BOUND_BOTH' if near_q and near_a else 'NEAR_UPPER_BOUND_QUALIFIED' if near_q else 'NEAR_UPPER_BOUND_AROMATIC'
    elif dir_q and dir_a:
        category = 'SAME_DIRECTION' if dir_q == dir_a else 'OPPOSITE_DIRECTION'
    elif dir_q:
        category = 'QUALIFIED_SAME_SIGN_AROMATIC_NOT_REPRODUCED'
    else:
        category = 'UNRESOLVED'
    return {'category': category, 'delta_qualified': dq, 'delta_aromatic': da, 'direction_qualified': dir_q,
            'direction_aromatic': dir_a, 'near_upper_bound_qualified': bool(near_q), 'near_upper_bound_aromatic': bool(near_a)}


def overall_category(categories):
    """Statement for the whole contrast, summarised only over the blocks not near the upper bound: if these blocks fall in the same row, that row is used; otherwise "varies by time segment".

    Incomplete starts is a state of the whole contrast (all seven blocks incomplete at once); it is listed separately and not merged with "all blocks near the upper bound".
    """
    if any(c == 'INCOMPLETE_STARTS' for c in categories):
        return 'INCOMPLETE_STARTS'
    used = [c for c in categories if not c.startswith('NEAR_UPPER_BOUND')]
    if not used:
        return 'ALL_BLOCKS_NEAR_UPPER_BOUND'
    return used[0] if len(set(used)) == 1 else 'VARIES_BY_BLOCK'


def pool_step(lab0, ids0, masks0, lab1, ids1, edges1, n):
    """Cross-component pre-contact pool on one pair of time endpoints, and its successors (sections 6, 6.1).

    lab0, lab1: qualified-graph component label of each peptide at the two endpoints; ids0/masks0, ids1: molecule pairs with an aromatic contact at the two endpoints (and the masks at the earlier endpoint);
    edges1: qualified edges at the later endpoint (pair indices, ascending).
    Returns (table of record counts, 5 layout classes × 4 outcomes, number of newly formed cross-component qualified edges, number of these whose earlier endpoint was in the pool).
    """
    table = np.zeros((len(CLASSES), len(OUTCOMES)), dtype=np.int64)
    a0, b0 = ids0 // n, ids0 % n
    in_pool = lab0[a0] != lab0[b0]
    pid, cls = ids0[in_pool], CLASS_OF_MASK[masks0[in_pool]]
    need(bool((cls >= 0).all()), 'pool_pair_without_layout_bit')
    a, b = pid // n, pid % n
    direct = np.isin(pid, edges1, assume_unique=True)
    same = lab1[a] == lab1[b]
    kept = np.isin(pid, ids1, assume_unique=True)
    outcome = np.where(direct, 0, np.where(same, 1, np.where(kept, 2, 3)))
    np.add.at(table, (cls, outcome), 1)
    ea, eb = edges1 // n, edges1 % n
    fresh = edges1[lab0[ea] != lab0[eb]]
    return table, int(fresh.size), int(np.isin(fresh, pid, assume_unique=True).sum())


def conformation_tables(d, phi, n0, n1, ns):
    """Integer tables of section 7. d: (F, n) nm; phi: (F, n, 2) degrees; n0, n1, ns: (F, n). Converted to double precision before binning."""
    d = np.asarray(d, dtype=np.float64).ravel()
    phi = np.asarray(phi, dtype=np.float64).reshape(-1, 2)
    n0, n1, ns = (np.asarray(x, dtype=np.int64).ravel() for x in (n0, n1, ns))
    ok_d = np.isfinite(d) & (d >= 0)
    di = np.where(ok_d, np.floor(np.where(ok_d, d, 0.0) * 100.0), -1).astype(np.int64)
    in_d = ok_d & (di < D_BINS)
    out = {'d_hist': np.bincount(di[in_d], minlength=D_BINS).astype(np.int64),
           'd_ge_3nm': np.int64((ok_d & (di >= D_BINS)).sum()), 'd_missing': np.int64((~ok_d).sum()),
           'phi_hist': np.zeros((2, PHI_BINS), np.int64), 'phi_missing': np.zeros(2, np.int64),
           'joint_d_phi': np.zeros((2, D_BINS, PHI_BINS), np.int64), 'joint_outside': np.zeros(2, np.int64)}
    for k in range(2):
        p = phi[:, k]
        ok_p = np.isfinite(p) & (p >= -180.0) & (p <= 180.0)
        pi = np.where(ok_p, np.floor((np.where(ok_p, p, 0.0) + 180.0) / 5.0), -1).astype(np.int64)
        pi[pi == PHI_BINS] = 0                                    # exactly 180° is merged into the first bin
        out['phi_hist'][k] = np.bincount(pi[ok_p], minlength=PHI_BINS)
        out['phi_missing'][k] = (~ok_p).sum()
        both = in_d & ok_p
        np.add.at(out['joint_d_phi'][k], (di[both], pi[both]), 1)
        out['joint_outside'][k] = (~both).sum()
    out['bin_count'] = out['d_hist'].copy()
    for name, x in (('bin_sum_n0', n0), ('bin_sum_n1', n1), ('bin_sum_ns', ns)):
        out[name] = np.rint(np.bincount(di[in_d], weights=x[in_d].astype(np.float64), minlength=D_BINS)).astype(np.int64)
    return out


def has_value(count):
    return count >= SUPPORT


def reportable(counts):
    """One cell of one arm: reported only if at least two starts have a value."""
    return sum(1 for c in counts if c is not None and has_value(c)) >= 2


# ------------------------------------------------------------------ array reading

def load_npz(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


class Grid:
    """Rows taken by time from one array file."""

    def __init__(self, z, rows):
        self.z, self.rows = z, np.asarray(rows, dtype=np.int64)
        self.n = int(z['comp_label'].shape[1])
        self.t_ps = z['time_ps'][self.rows].astype(np.float64)
        self._fold = {}

    def __len__(self):
        return len(self.rows)

    def _span(self, ptr, i):
        r = int(self.rows[i])
        return int(self.z[ptr][r]), int(self.z[ptr][r + 1])

    def labels(self, i):
        return self.z['comp_label'][int(self.rows[i])].astype(np.int64)

    def sizes(self, i):
        a, b = self._span('comp_ptr', i)
        return self.z['comp_size'][a:b].astype(np.int64)

    def ranks(self, i):
        a, b = self._span('comp_ptr', i)
        return self.z['comp_rank'][a:b].astype(np.int64)

    def keys(self, i):
        a, b = self._span('sk_ptr', i)
        return self.z['sk_key'][a:b].astype(np.int64)

    def edge_uv(self, i):
        a, b = self._span('eg_ptr', i)
        return self.z['eg_u'][a:b].astype(np.int64), self.z['eg_v'][a:b].astype(np.int64)

    def edge_ids(self, i):
        u, v = self.edge_uv(i)
        need(bool((u < v).all()), 'edge_not_small_large')
        return np.sort(u * self.n + v)

    def fold(self, i):
        if i not in self._fold:
            self._fold[i] = fold_keys(self.keys(i), self.n)
        return self._fold[i]


def normal_arm(arm):
    return 'HPRIME' if arm in ("H'", 'Hprime', 'H_PRIME', 'HPRIME') else arm


def check_identity(m, where):
    """The identity in the array metadata must be exactly the identity of this run in the expected list; runs outside the list are not accepted."""
    want = EXPECTED_RUNS.get(m['run'])
    need(want is not None, 'run_not_in_the_expected_list:%s (%s)' % (m['run'], where))
    got = {'sequence': m['sequence'], 'arm': normal_arm(m['arm']), 'common_id': m['common_id']}
    need(all(got[k] == want[k] for k in got), 'run_identity_differs_from_the_expected_list:%s (%s)' % (m['run'], where))
    return want


def discover(array_dirs, early_dirs):
    """Finds the 1 ns array and the fine-grid array of each run. Reads only their small metadata files, not the arrays.

    Refuses (raises, does not continue): a run outside the list; metadata identity not matching the list; the 1 ns array or the fine-grid array of the same run appearing twice;
    the same comparison identity (sequence, arm, common start) appearing twice.
    """
    runs = {}
    for d in array_dirs or []:
        for p in sorted(Path(d).glob('*.npz')):
            if p.name.endswith('.early.npz'):
                continue
            m = json.loads(p.with_suffix('.json').read_bytes())
            need(m['run'] not in runs, 'run_listed_twice:' + m['run'])
            want = check_identity(m, str(p))
            runs[m['run']] = {'run': m['run'], 'sequence': want['sequence'], 'arm': want['arm'], 'common_id': want['common_id'],
                              'family': want['family'], 'npz': str(p), 'meta': str(p.with_suffix('.json')),
                              'status': m['status'], 'npz_sha256_in_meta': m['npz']['sha256'], 'early': None}
    for d in early_dirs or []:
        for p in sorted(Path(d).glob('*.early.npz')):
            meta = Path(str(p)[:-len('.npz')] + '.json')
            m = json.loads(meta.read_bytes())
            check_identity(m, str(p))
            need(m['run'] in runs, 'early_array_without_grid_array:' + m['run'])
            need(runs[m['run']]['early'] is None, 'early_array_listed_twice:' + m['run'])
            runs[m['run']]['early'] = {'npz': str(p), 'meta': str(meta), 'status': m['status'], 'npz_sha256_in_meta': m['npz']['sha256']}
    identities = [(r['sequence'], r['arm'], r['common_id']) for r in runs.values()]
    need(len(set(identities)) == len(identities), 'comparison_identity_listed_twice')
    return runs


def admit(runs):
    """Admission conditions of sections 2 and 11 of the pre-read note; gives a status for each entry of the fixed 36-run expected list.

    Returns (readable runs, notes on runs not admitted or without a fine grid, 36-row status table). The status table has one row per expected run, missing ones included.
    """
    good, notes, table = {}, [], []
    for name, want in EXPECTED_RUNS.items():
        row = dict(run=name, **want)
        r = runs.get(name)
        if r is None:
            notes.append({'run': name, 'excluded': True, 'reason': 'array_missing'})
            table.append(dict(row, state='NOT_READ_ARRAY_MISSING', fine_grid=None))
            continue
        r['npz_sha256'] = file_sha(r['npz'])
        if r['status'] not in GOOD_GRID or r['npz_sha256'] != r['npz_sha256_in_meta']:
            notes.append({'run': name, 'excluded': True, 'reason': 'grid_array_status_or_sha:' + str(r['status'])})
            table.append(dict(row, state='NOT_READ_ARRAY_STATUS_OR_SHA', fine_grid=None))
            continue
        e, fine = r['early'], 'READ'
        if e is None:
            fine = 'ABSENT'
            notes.append({'run': name, 'excluded': False, 'reason': 'no_fine_array'})
        else:
            e['npz_sha256'] = file_sha(e['npz'])
            if e['status'] not in GOOD_FINE or e['npz_sha256'] != e['npz_sha256_in_meta']:
                fine = 'NOT_READ_STATUS_OR_SHA'
                notes.append({'run': name, 'excluded': False, 'reason': 'fine_array_status_or_sha:' + str(e['status'])})
                r['early'] = None
        good[name] = r
        table.append(dict(row, state='READ' if fine == 'READ' else 'READ_WITHOUT_FINE_GRID', fine_grid=fine))
    need(set(runs) <= set(EXPECTED_RUNS) and len(table) == len(EXPECTED_RUNS), 'expected_list_bookkeeping')
    return good, notes, table


# ------------------------------------------------------------------ readings of each run (called only after locking)

def initial_state(grid, source):
    if grid is None:
        return {'source': 'absent'}
    n = grid.n
    sizes = grid.sizes(0)
    z, r = grid.z, int(grid.rows[0])
    union = z['n_site0'][r].astype(np.int64) + z['n_site1'][r].astype(np.int64) - z['n_shared'][r].astype(np.int64)
    return {'source': source, 'time_ps': float(grid.t_ps[0]), 'n_components': int(len(sizes)), 'n_singletons': int((sizes == 1).sum()),
            'lcc': float(sizes.max() / n), 'fraction_with_aromatic_partner': float((union > 0).sum() / n)}


def aromatic_largest(grid):
    out = np.zeros(len(grid), dtype=np.int64)
    for i in range(len(grid)):
        ids, _ = grid.fold(i)
        out[i] = component_sizes(components(grid.n, ids // grid.n, ids % grid.n))[0]
    return out


def pool_series(grid, lag):
    m = len(grid) - lag
    tables = np.zeros((m, len(CLASSES), len(OUTCOMES)), dtype=np.int64)
    fresh, from_pool = np.zeros(m, np.int64), np.zeros(m, np.int64)
    for i in range(m):
        ids0, masks0 = grid.fold(i)
        ids1, _ = grid.fold(i + lag)
        tables[i], fresh[i], from_pool[i] = pool_step(grid.labels(i), ids0, masks0, grid.labels(i + lag), ids1, grid.edge_ids(i + lag), grid.n)
    return tables, fresh, from_pool


def pool_summary(tables, fresh, from_pool):
    table = tables.sum(axis=0)
    total, frames = int(table.sum()), int(len(tables))
    outcomes = table.sum(axis=0)
    return {'start_frames': frames, 'pool_records': total, 'pool_mean_per_frame': (total / frames) if frames else None,
            'outcomes': [int(x) for x in outcomes], 'outcome_fractions': [float(x / total) for x in outcomes] if total else None,
            'class_records': [int(x) for x in table.sum(axis=1)],
            'class_shares': [float(x / total) for x in table.sum(axis=1)] if total else None,      # layout composition of the pool (section 6.1)
            'by_class': [[int(x) for x in row] for row in table],
            'new_cross_component_edges': int(fresh.sum()), 'new_cross_component_edges_from_pool': int(from_pool.sum()),
            'from_pool_share': float(from_pool.sum() / fresh.sum()) if fresh.sum() else None}


def local_window(z, rows):
    n0, n1, ns = (z[k][rows].astype(np.int64) for k in ('n_site0', 'n_site1', 'n_shared'))
    frames, n = n0.shape
    per_frame = coarse_counts(n0, n1, ns)
    both = per_frame[0] + per_frame[1] + per_frame[2]
    valid = both > 0
    d = z['d_nm'][rows].astype(np.float64)
    tables = conformation_tables(d, z['phi_deg'][rows], n0, n1, ns)
    union = n0 + n1 - ns
    summary = {'frames': int(frames), 'peptide_frames': int(frames * n),
               'sum': {'n_site0': int(n0.sum()), 'n_site1': int(n1.sum()), 'n_shared': int(ns.sum()), 'union': int(union.sum())},
               'mean': {'n_site0': float(n0.mean()), 'n_site1': float(n1.mean()), 'n_shared': float(ns.mean()), 'union': float(union.mean())},
               'hist': {k: [int(c) for c in np.bincount(np.minimum(x, PARTNER_CAP).ravel(), minlength=PARTNER_CAP + 1)]
                        for k, x in (('n_site0', n0), ('n_site1', n1), ('n_shared', ns))},
               'coarse_sum': {k: int(v.sum()) for k, v in zip(COARSE, per_frame)},
               'coarse_fraction_all_peptides': {k: float(np.mean(v / n)) for k, v in zip(COARSE, per_frame)},
               'frames_with_both_site_peptides': int(valid.sum()),
               'coarse_fraction_among_both': {k: (float(np.mean(v[valid] / both[valid])) if valid.any() else None) for k, v in zip(COARSE[:3], per_frame[:3])},
               'd_mean_nm': float(d[np.isfinite(d)].mean()) if np.isfinite(d).any() else None,
               'd_ge_3nm': int(tables['d_ge_3nm']), 'd_missing': int(tables['d_missing']), 'phi_missing': [int(x) for x in tables['phi_missing']]}
    return summary, tables


def analyse_run(z1, ze):
    """All readings of one run. z1: 1 ns array; ze: fine-grid array or None. Returns (summary that can be written to JSON, large tables)."""
    n = int(z1['comp_label'].shape[1])
    need(n == N_BOX, 'size_bins_are_defined_for_600_peptides')
    t1 = z1['time_ps'].astype(np.float64)
    rows = np.flatnonzero(t1 > 0)
    need(len(rows) == GRID_FRAMES and np.array_equal(t1[rows], 500.0 + 1000.0 * np.arange(GRID_FRAMES)), 'grid_is_not_0.5_to_349.5_ns')
    grid = Grid(z1, rows)
    fine = None
    if ze is not None:
        need(np.array_equal(ze['time_ps'].astype(np.float64), 100.0 * np.arange(FINE_FRAMES)) and ze['comp_label'].shape[1] == n, 'fine_grid_is_not_0_to_50_ns')
        fine = Grid(ze, np.arange(FINE_FRAMES))
    out, tab = {'n': n, 'has_fine_grid': fine is not None}, {}

    # section 3
    if t1[0] == 0.0:
        out['initial_0ps'] = initial_state(Grid(z1, [0]), 'grid_array')
    elif fine is not None:
        out['initial_0ps'] = initial_state(Grid(ze, [0]), 'fine_array')
    else:
        out['initial_0ps'] = initial_state(None, 'absent')

    # sections 4, 5 (1 ns grid)
    lcc_q = z1['lcc'][rows].astype(np.float64)
    p = z1['P'][rows].astype(np.int64)
    bins = np.zeros((GRID_FRAMES, len(SIZE_BINS)), np.int64)
    second = np.zeros(GRID_FRAMES, np.int64)
    for i in range(GRID_FRAMES):
        sizes = grid.sizes(i)
        need(int(sizes.sum()) == n, 'component_sizes_do_not_sum_to_n')
        bins[i], second[i] = size_bin_counts(sizes), second_largest(sizes)
    lcc_a = aromatic_largest(grid) / n
    full = [name for name, a, b in BLOCKS if int(p[a:b].sum()) == b - a]
    if fine is not None:
        span = first_sampled_spanning(fine.t_ps, ze['P'].astype(np.int64), grid.t_ps, p)
    else:
        span = first_sampled_spanning(None, None, t1, z1['P'].astype(np.int64))
    out['organisation'] = {
        'lcc_block_mean': {name: float(lcc_q[a:b].mean()) for name, a, b in BLOCKS},
        'lcc_main_mean': float(lcc_q[MAIN[0]:MAIN[1]].mean()),
        'second_largest_block_mean': {name: float(second[a:b].mean() / n) for name, a, b in BLOCKS},
        'size_bin_fraction_block_mean': {name: [float(x) for x in bins[a:b].sum(axis=0) / (n * (b - a))] for name, a, b in BLOCKS},
        'P_frames_block': {name: int(p[a:b].sum()) for name, a, b in BLOCKS},
        'P_frames_main': int(p[MAIN[0]:MAIN[1]].sum()), 'P_frames_companion': int(p[COMPANION[0]:COMPANION[1]].sum()),
        'P_fraction_main': float(p[MAIN[0]:MAIN[1]].mean()), 'P_fraction_companion': float(p[COMPANION[0]:COMPANION[1]].mean()),
        'first_full_block_of_seven': full[0] if full else None,
        'first_full_block_of_main_six': next((b for b in full if b != 'E0'), None),
        'first_sampled_spanning': span,
        'end_state': {'P_frames_B6': int(p[300:350].sum()), 'lcc_mean_B6': float(lcc_q[300:350].mean())}}
    out['aromatic_graph'] = {'lcc_block_mean': {name: float(lcc_a[a:b].mean()) for name, a, b in BLOCKS},
                             'lcc_main_mean': float(lcc_a[MAIN[0]:MAIN[1]].mean())}
    tab.update(grid_time_ps=grid.t_ps, grid_lcc_qualified=lcc_q, grid_lcc_aromatic=lcc_a, grid_P=p.astype(np.int8),
               grid_size_bin_molecules=bins, grid_second_largest_molecules=second)

    # sections 6, 6.1
    pool = {}
    tables, fresh, from_pool = pool_series(grid, 1)
    cells = {name: pool_summary(tables[a:min(b, len(tables))], fresh[a:min(b, len(tables))], from_pool[a:min(b, len(tables))]) for name, a, b in BLOCKS}
    cells['MAIN'] = pool_summary(tables[MAIN[0]:], fresh[MAIN[0]:], from_pool[MAIN[0]:])
    pool['lag1ns_grid1ns'] = cells
    tab.update(pool_lag1ns_grid1ns_tables=tables, pool_lag1ns_grid1ns_new_edges=fresh, pool_lag1ns_grid1ns_new_edges_from_pool=from_pool)
    if fine is not None:
        lcc_qf = ze['lcc'].astype(np.float64)
        lcc_af = aromatic_largest(fine) / n
        tab.update(fine_time_ps=fine.t_ps, fine_lcc_qualified=lcc_qf, fine_lcc_aromatic=lcc_af, fine_P=ze['P'].astype(np.int8))
        at = [int(round(t * 10)) for t in DISPLAY_NS]
        out['aromatic_graph']['display'] = {'times_ns': list(DISPLAY_NS), 'lcc_qualified': [float(lcc_qf[i]) for i in at],
                                            'lcc_aromatic': [float(lcc_af[i]) for i in at]}
        for key, lag in (('lag1ns_fine', 10), ('lag100ps_fine', 1)):
            tables, fresh, from_pool = pool_series(fine, lag)
            cells = {}
            for k in range(5):
                a, b = 100 * k, min(100 * k + 100, len(tables))
                cells['S%d' % k] = pool_summary(tables[a:b], fresh[a:b], from_pool[a:b])
            cells['ALL'] = pool_summary(tables, fresh, from_pool)
            pool[key] = cells
            tab.update({'pool_%s_tables' % key: tables, 'pool_%s_new_edges' % key: fresh, 'pool_%s_new_edges_from_pool' % key: from_pool})
    out['pool'] = pool

    # section 7
    out['local'] = {}
    for name, (a, b) in (('MAIN', MAIN), ('E0', (0, 50))):
        summary, tables = local_window(z1, rows[a:b])
        out['local'][name] = summary
        tab.update({'local_%s_%s' % (name, k): v for k, v in tables.items()})
    return out, tab


# ------------------------------------------------------------------ summaries of arms and contrasts

def scalar_readings(res):
    """Per-run numerical readings (used for the contrast tables of section 8)."""
    out = {}
    org, aro = res['organisation'], res['aromatic_graph']
    for b in BLOCK_NAMES:
        out['lcc_qualified.' + b] = org['lcc_block_mean'][b]
        out['lcc_aromatic.' + b] = aro['lcc_block_mean'][b]
        out['second_largest.' + b] = org['second_largest_block_mean'][b]
        out['P_frames.' + b] = org['P_frames_block'][b]
        for label, value in zip(SIZE_LABELS, org['size_bin_fraction_block_mean'][b]):
            out['size_bin_%s.%s' % (label, b)] = value
    out.update({'lcc_qualified.MAIN': org['lcc_main_mean'], 'lcc_aromatic.MAIN': aro['lcc_main_mean'],
                'P_frames.MAIN': org['P_frames_main'], 'P_frames.COMPANION': org['P_frames_companion']})
    for grid_name, cells in res['pool'].items():
        for cell, c in cells.items():
            base = 'pool.%s.%s.' % (grid_name, cell)
            out[base + 'mean_per_frame'] = c['pool_mean_per_frame']
            for k, name in enumerate(OUTCOMES):
                out[base + name] = c['outcome_fractions'][k] if c['outcome_fractions'] else None
            out[base + 'new_edges_from_pool_share'] = c['from_pool_share']
    for window, loc in res['local'].items():
        base = 'local.%s.' % window
        for k in ('n_site0', 'n_site1', 'n_shared', 'union'):
            out[base + 'mean_' + k] = loc['mean'][k]
        out[base + 'd_mean_nm'] = loc['d_mean_nm']
        for k in COARSE:
            out[base + 'fraction_all.' + k] = loc['coarse_fraction_all_peptides'][k]
        for k in COARSE[:3]:
            out[base + 'fraction_among_both.' + k] = loc['coarse_fraction_among_both'][k]
    return out


def build_contrasts(results):
    """The fixed eight contrasts: within one sequence, each non-A arm versus the A arm, with one slot for each of the three common starts (sections 5, 8).

    A slot with a missing run is left None and the contrast still keeps its row; "same sign" and the per-block classification are judged only when all three starts are present.
    """
    contrasts = []
    for sequence, arm in EXPECTED_CONTRASTS:
        starts = expected_starts(sequence)
        names_arm, names_a = [run_name(x, arm) for x in starts], [run_name(x, 'A') for x in starts]
        paired = [x in results and y in results for x, y in zip(names_arm, names_a)]
        state = 'COMPLETE' if all(paired) else 'INCOMPLETE_STARTS' if any(paired) else 'NO_PAIRED_START'
        ra = [scalar_readings(results[x]) if x in results else None for x in names_arm]
        rb = [scalar_readings(results[y]) if y in results else None for y in names_a]
        deltas = {}
        for key in sorted(set().union(*[set(r) for r in ra + rb if r is not None])):
            va = [None if r is None else r.get(key) for r in ra]
            vb = [None if r is None else r.get(key) for r in rb]
            d = [None if (x is None or y is None) else float(x - y) for x, y in zip(va, vb)]
            complete = all(x is not None for x in d)
            deltas[key] = {'arm': va, 'A': vb, 'delta': d, 'same_sign': bool(direction(d) != 0) if complete else None}

        def block_means(names, graph, b):
            return [results[x][graph]['lcc_block_mean'][b] if x in results else None for x in names]
        blocks = {b: classify_block(block_means(names_arm, 'organisation', b), block_means(names_a, 'organisation', b),
                                    block_means(names_arm, 'aromatic_graph', b), block_means(names_a, 'aromatic_graph', b)) for b in BLOCK_NAMES}
        categories = [blocks[b]['category'] for b in BLOCK_NAMES]
        contrasts.append({'family': FAMILY[sequence], 'sequence': sequence, 'arm': arm, 'versus': 'A', 'starts': starts, 'state': state,
                          'runs_arm': names_arm, 'runs_A': names_a, 'paired': paired,
                          'graph_sensitivity': {'blocks': blocks, 'overall': overall_category(categories),
                                                'blocks_near_upper_bound': [b for b in BLOCK_NAMES if blocks[b]['category'].startswith('NEAR_UPPER_BOUND')],
                                                'blocks_classified': [b for b in BLOCK_NAMES if not blocks[b]['category'].startswith('NEAR_UPPER_BOUND')
                                                                      and blocks[b]['category'] != 'INCOMPLETE_STARTS']},
                          'deltas': deltas})
    return contrasts


def layout_support(results):
    """Section 6.1: compares only the two classes that can enter the pool by definition (one edge, strict dual). The reporting line is counted per run window; reported only if at least two starts have a value.

    The fixed twelve arms and three start slots all keep rows; a slot with a missing run or without a fine grid is recorded as None.
    """
    out = []
    for sequence, _, arms in EXPECTED_SEQUENCES:
        starts = expected_starts(sequence)
        for arm in arms:
            names = [run_name(x, arm) for x in starts]
            for grid_name, cells in POOL_WINDOWS.items():
                for cell in cells:
                    for cls in POOL_CLASSES:
                        k = CLASSES.index(cls)
                        records, fractions = [], []
                        for name in names:
                            c = results[name]['pool'].get(grid_name, {}).get(cell) if name in results else None
                            if c is None:
                                records.append(None)
                                fractions.append(None)
                                continue
                            records.append(c['class_records'][k])
                            row = c['by_class'][k]
                            fractions.append([float(x / sum(row)) for x in row] if has_value(sum(row)) else None)
                        ok = reportable(records)
                        out.append({'family': FAMILY[sequence], 'sequence': sequence, 'arm': arm, 'grid': grid_name, 'window': cell, 'class': cls,
                                    'starts': starts, 'runs': names, 'start_records': records, 'reportable': bool(ok),
                                    'outcome_fractions': fractions if ok else None})
    return out


def layout_consistency(results):
    """Consistency diagnostic of section 6.1: record counts in the pool of the three classes that by definition should not enter the pool (two-by-two, three-edge, four-edge).

    By definition these should be 0. If not 0 they are still listed and first investigated as a consistency problem of the contact definition and periodic handling; they are not a scientific reading, and no successor fractions are given.
    One row per expected run and per set of time pairs (summed over all earlier endpoints of that set of time pairs).
    """
    rows = []
    for name, want in EXPECTED_RUNS.items():
        for grid_name in POOL_GRIDS:
            row = {'run': name, 'sequence': want['sequence'], 'arm': want['arm'], 'start': want['common_id'], 'grid': grid_name}
            cells = results[name]['pool'].get(grid_name) if name in results else None
            if cells is None:
                rows.append(dict(row, state='NOT_READ' if name not in results else 'NO_FINE_GRID', pool_records=None,
                                 records={c: None for c in CLASSES}, consistent_with_definition=None))
                continue
            whole = [cells[c] for c in (('E0', 'MAIN') if grid_name == 'lag1ns_grid1ns' else ('ALL',))]     # non-overlapping; together they are all time pairs
            records = {c: int(sum(w['class_records'][k] for w in whole)) for k, c in enumerate(CLASSES)}
            rows.append(dict(row, state='READ', pool_records=int(sum(w['pool_records'] for w in whole)), records=records,
                             consistent_with_definition=all(records[c] == 0 for c in CLASSES if c not in POOL_CLASSES)))
    return rows


def same_bin_rows(results, tables):
    """Same-distance-bin comparison of section 7: each of the fixed eight contrasts keeps one summary row; within one bin a contrast lists only the starts where both arms have a value."""
    rows, summary = [], []
    for sequence, arm in EXPECTED_CONTRASTS:
        starts = expected_starts(sequence)
        names_arm, names_a = [run_name(x, arm) for x in starts], [run_name(x, 'A') for x in starts]
        paired = [x in tables and y in tables for x, y in zip(names_arm, names_a)]
        state = 'COMPLETE' if all(paired) else 'INCOMPLETE_STARTS' if any(paired) else 'NO_PAIRED_START'
        for window in ('MAIN', 'E0'):
            def counts(names):
                have = [tables[x]['local_%s_bin_count' % window] for x in names if x in tables]
                return np.array(have, dtype=np.int64).reshape(len(have), D_BINS)
            ok_arm = (counts(names_arm) >= SUPPORT).sum(axis=0) >= 2
            ok_a = (counts(names_a) >= SUPPORT).sum(axis=0) >= 2
            listed = 0
            for bin_index in np.flatnonzero(ok_arm & ok_a):
                for start, x, y, both in zip(starts, names_arm, names_a, paired):
                    if not both:
                        continue
                    ta, tb = tables[x], tables[y]
                    ca, cb = int(ta['local_%s_bin_count' % window][bin_index]), int(tb['local_%s_bin_count' % window][bin_index])
                    if not (has_value(ca) and has_value(cb)):
                        continue
                    row = {'family': FAMILY[sequence], 'sequence': sequence, 'arm': arm, 'window': window, 'd_bin_low_nm': float(round(int(bin_index) * 0.01, 2)),
                           'start': start, 'peptide_frames_arm': ca, 'peptide_frames_A': cb}
                    for key, short in (('bin_sum_n0', 'n_site0'), ('bin_sum_n1', 'n_site1'), ('bin_sum_ns', 'n_shared')):
                        ma = float(ta['local_%s_%s' % (window, key)][bin_index] / ca)
                        mb = float(tb['local_%s_%s' % (window, key)][bin_index] / cb)
                        row.update({'mean_%s_arm' % short: ma, 'mean_%s_A' % short: mb, 'delta_%s' % short: ma - mb})
                    rows.append(row)
                    listed += 1
            summary.append({'family': FAMILY[sequence], 'sequence': sequence, 'arm': arm, 'window': window, 'state': state,
                            'starts_paired': int(sum(paired)), 'bins_reportable_in_arm': int(ok_arm.sum()), 'bins_reportable_in_A': int(ok_a.sum()),
                            'bins_reportable_in_both': int((ok_arm & ok_a).sum()), 'start_rows_listed': listed})
    return rows, summary


# ------------------------------------------------------------------ output

def fmt(x, nd=3):
    if x is None:
        return '—'
    if isinstance(x, bool):
        return 'yes' if x else 'no'
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return ('%.' + str(nd) + 'f') % float(x)


def write_tsv(path, header, rows):
    with Path(path).open('w', encoding='utf-8') as fh:
        fh.write('\t'.join(header) + '\n')
        for row in rows:
            fh.write('\t'.join('' if row.get(k) is None else (repr(float(row[k])) if isinstance(row[k], float) else str(row[k])) for k in header) + '\n')


def write_tables(out, results):
    """Long tables. Every expected run and every expected contrast keeps a row; rows without values state their status and leave the value columns empty."""
    runs, expected = results['runs'], results['expected_runs']
    write_tsv(out / 'RUNS.tsv', ['run', 'family', 'sequence', 'arm', 'start', 'state', 'fine_grid'],
              [dict(e, start=e['common_id']) for e in expected])
    rows = []
    for e in expected:
        r = runs.get(e['run'])
        for b in BLOCK_NAMES:
            row = {'run': e['run'], 'sequence': e['sequence'], 'arm': e['arm'], 'start': e['common_id'], 'state': e['state'], 'block': b}
            if r is not None:
                row.update({'lcc_qualified': r['organisation']['lcc_block_mean'][b], 'lcc_aromatic': r['aromatic_graph']['lcc_block_mean'][b],
                            'second_largest': r['organisation']['second_largest_block_mean'][b], 'P_frames': r['organisation']['P_frames_block'][b]})
                row.update({'size_' + label: v for label, v in zip(SIZE_LABELS, r['organisation']['size_bin_fraction_block_mean'][b])})
            rows.append(row)
    write_tsv(out / 'ORG_BLOCKS.tsv', ['run', 'sequence', 'arm', 'start', 'state', 'block', 'lcc_qualified', 'lcc_aromatic', 'second_largest', 'P_frames']
              + ['size_' + x for x in SIZE_LABELS], rows)
    rows = []
    for e in expected:
        r = runs.get(e['run'])
        for grid_name in POOL_GRIDS:
            for cell in POOL_CELLS[grid_name]:
                row = {'run': e['run'], 'sequence': e['sequence'], 'arm': e['arm'], 'start': e['common_id'], 'grid': grid_name, 'cell': cell}
                c = r['pool'].get(grid_name, {}).get(cell) if r is not None else None
                if c is None:
                    row['state'] = e['state'] if r is None else 'NO_FINE_GRID'
                    rows.append(row)
                    continue
                row.update({'state': 'READ', 'start_frames': c['start_frames'], 'pool_records': c['pool_records'], 'pool_mean_per_frame': c['pool_mean_per_frame'],
                            'new_cross_component_edges': c['new_cross_component_edges'], 'new_edges_from_pool': c['new_cross_component_edges_from_pool'],
                            'from_pool_share': c['from_pool_share']})
                for k, o in enumerate(OUTCOMES):
                    row['n_' + o] = c['outcomes'][k]
                    row['f_' + o] = c['outcome_fractions'][k] if c['outcome_fractions'] else None
                for k, cls in enumerate(CLASSES):
                    row['records_' + cls] = c['class_records'][k]
                    row['share_' + cls] = c['class_shares'][k] if c['class_shares'] else None
                    for j, o in enumerate(OUTCOMES):
                        row['n_%s_%s' % (cls, o)] = c['by_class'][k][j]
                rows.append(row)
    header = ['run', 'sequence', 'arm', 'start', 'grid', 'cell', 'state', 'start_frames', 'pool_records', 'pool_mean_per_frame'] + ['n_' + o for o in OUTCOMES] \
        + ['f_' + o for o in OUTCOMES] + ['new_cross_component_edges', 'new_edges_from_pool', 'from_pool_share'] + ['records_' + c for c in CLASSES] \
        + ['share_' + c for c in CLASSES] + ['n_%s_%s' % (c, o) for c in CLASSES for o in OUTCOMES]
    write_tsv(out / 'POOL.tsv', header, rows)
    rows = []
    for c in results['contrasts']:
        base = {'family': c['family'], 'sequence': c['sequence'], 'arm': c['arm'], 'contrast_state': c['state']}
        base.update({'start_%d' % (i + 1): x for i, x in enumerate(c['starts'])})
        if not c['deltas']:
            rows.append(dict(base, reading='(no run on either side)'))
            continue
        for key, d in sorted(c['deltas'].items()):
            row = dict(base, reading=key, same_sign=d['same_sign'])
            for i in range(3):
                row.update({'arm_%d' % (i + 1): d['arm'][i], 'A_%d' % (i + 1): d['A'][i], 'delta_%d' % (i + 1): d['delta'][i]})
            rows.append(row)
    write_tsv(out / 'CONTRASTS.tsv', ['family', 'sequence', 'arm', 'contrast_state', 'reading', 'same_sign']
              + [x % i for i in (1, 2, 3) for x in ('start_%d', 'arm_%d', 'A_%d', 'delta_%d')], rows)
    write_tsv(out / 'SAME_BIN.tsv', ['family', 'sequence', 'arm', 'window', 'd_bin_low_nm', 'start', 'peptide_frames_arm', 'peptide_frames_A']
              + [x % q for q in ('n_site0', 'n_site1', 'n_shared') for x in ('mean_%s_arm', 'mean_%s_A', 'delta_%s')], results['same_bin_rows'])
    rows = [dict({k: v for k, v in x.items() if k != 'records'}, **{'records_' + c: x['records'][c] for c in CLASSES}) for x in results['layout_consistency']]
    write_tsv(out / 'LAYOUT_CHECK.tsv', ['run', 'sequence', 'arm', 'start', 'grid', 'state', 'pool_records'] + ['records_' + c for c in CLASSES]
              + ['consistent_with_definition'], rows)


CATEGORY_ZH = {'SAME_DIRECTION': 'two graphs in the same direction (first row of the table)',
               'QUALIFIED_SAME_SIGN_AROMATIC_NOT_REPRODUCED': 'qualified graph same sign at three starts, aromatic graph did not reproduce this consistent direction (second row of the table)',
               'OPPOSITE_DIRECTION': 'two graphs in opposite directions (third row of the table)', 'UNRESOLVED': 'unresolved',
               'NEAR_UPPER_BOUND_QUALIFIED': 'qualified graph near the upper bound', 'NEAR_UPPER_BOUND_AROMATIC': 'aromatic graph near the upper bound', 'NEAR_UPPER_BOUND_BOTH': 'both graphs near the upper bound',
               'INCOMPLETE_STARTS': 'incomplete starts', 'VARIES_BY_BLOCK': 'varies by time segment', 'ALL_BLOCKS_NEAR_UPPER_BOUND': 'all blocks near the upper bound'}
SPAN_ZH = {'SPANNING_AT_0PS': 'already spanning at the first grid point', 'SPANNING_AT_FIRST_AVAILABLE_POINT': 'already spanning at the first available grid point', 'SAMPLED': 'sampled', 'NOT_SAMPLED': 'no sampled grid point spanning'}
ARM_ZH = {'A': 'A', 'H': 'H', 'HPRIME': 'H′', 'OFF': 'OFF'}
STATE_ZH = {'READ': 'admitted', 'READ_WITHOUT_FINE_GRID': 'admitted, no fine-grid readings', 'NOT_READ_ARRAY_MISSING': 'not admitted: array missing',
            'NOT_READ_ARRAY_STATUS_OR_SHA': 'not admitted: array status or sha not acceptable'}
FINE_ZH = {'READ': 'present', 'ABSENT': 'none', 'NOT_READ_STATUS_OR_SHA': 'status or sha not acceptable, not used', None: '—'}
CONTRAST_STATE_ZH = {'COMPLETE': 'all three starts present', 'INCOMPLETE_STARTS': 'incomplete starts', 'NO_PAIRED_START': 'no start that can be paired'}


def signed(values, pattern='%+.3f'):
    return ' / '.join('—' if x is None else pattern % x for x in values)


def render(out):
    """Generates the human-readable RESULTS.md from RESULTS.json. Only typesets; computes no new quantity. Every expected run and every expected contrast keeps a row."""
    out = Path(out)
    res = json.loads((out / 'RESULTS.json').read_bytes())
    runs, expected = res['runs'], res['expected_runs']
    order = [e['run'] for e in expected]
    state = {e['run']: e['state'] for e in expected}

    def absent(name, cells):
        return '| %s | %s |' % (name, STATE_ZH[state[name]]) + ' — |' * (cells - 1)
    L = ['# 1b read results', '',
         'Pre-read note `%s` (sha %s); program sha %s; locked at %s; computed at %s.' % (res['read_note']['file'], res['read_note']['sha256'][:16], res['program_sha256'][:16],
                                                           res['lock'].get('locked_utc'), res['computed_utc']),
         '', '- %d runs expected, %d entered the readings. The unit is the run; the arms of one sequence are paired by common start; no significance test is done and no effect threshold is set.' % (len(expected), len(runs)),
         '- Runs that did not enter the readings and runs without a fine grid keep a row with their status stated in every table below.',
         '- Long tables: `RUNS.tsv` (expected list and status), `ORG_BLOCKS.tsv` (per-block organisation readings), `POOL.tsv` (pre-contact pool), `CONTRASTS.tsv` (all contrasts relative to A), '
         '`SAME_BIN.tsv` (same distance bin), `LAYOUT_CHECK.tsv` (layout consistency diagnostic); per-frame series and histograms are in `TABLES.npz`.', '',
         '## Expected list and admission status', '', '| run | Status | Fine-grid array |', '|---|---|---|']
    for e in expected:
        L.append('| %s | %s | %s |' % (e['run'], STATE_ZH[e['state']], FINE_ZH[e['fine_grid']]))
    L.append('')

    L += ['## Initial state (0 ps, section 3)', '', '| run | Source | Components | Singleton components | Largest component | Fraction of peptides with an aromatic partner |', '|---|---|---:|---:|---:|---:|']
    for name in order:
        if name not in runs:
            L.append(absent(name, 5))
            continue
        s = runs[name]['initial_0ps']
        if s['source'] == 'absent':
            L.append('| %s | no 0 ps frame | — | — | — | — |' % name)
        else:
            L.append('| %s | %s | %d | %d | %s | %s |' % (name, {'grid_array': '1 ns array', 'fine_array': 'fine-grid array'}[s['source']], s['n_components'],
                                                        s['n_singletons'], fmt(s['lcc']), fmt(s['fraction_with_aromatic_partner'])))
    L += ['', '0 ps is the state after preparation and is not treated as a monomeric initial state. Component counts include singleton components. Whether the 0 ps grid point is spanning is shown below under "First grid point sampled as spanning".', '']

    L += ['## Organisation endpoints (section 4)', '', '### Block means of the largest component (qualified graph)', '', '| run | ' + ' | '.join(BLOCK_NAMES) + ' | Primary window |', '|---|' + '---:|' * (len(BLOCK_NAMES) + 1)]
    for name in order:
        if name not in runs:
            L.append(absent(name, len(BLOCK_NAMES) + 1))
            continue
        o = runs[name]['organisation']
        L.append('| %s | %s | %s |' % (name, ' | '.join(fmt(o['lcc_block_mean'][b]) for b in BLOCK_NAMES), fmt(o['lcc_main_mean'])))
    L += ['', 'E0 is 0.5–49.5 ns; B1–B6 are the six 50 ns blocks of the primary window. Component size distributions and the second-largest component are in `ORG_BLOCKS.tsv`.', '',
          '### Spanning occupancy', '', '| run | ' + ' | '.join(BLOCK_NAMES) + ' | Primary window /300 | Companion window /300 | First fully spanning block (seven blocks) | First fully spanning block (B1–B6) |', '|---|' + '---:|' * (len(BLOCK_NAMES) + 2) + '---|---|']
    for name in order:
        if name not in runs:
            L.append(absent(name, len(BLOCK_NAMES) + 4))
            continue
        o = runs[name]['organisation']
        L.append('| %s | %s | %d | %d | %s | %s |' % (name, ' | '.join(str(o['P_frames_block'][b]) for b in BLOCK_NAMES), o['P_frames_main'], o['P_frames_companion'],
                                                    o['first_full_block_of_seven'] or 'none', o['first_full_block_of_main_six'] or 'none'))
    L += ['', 'Each cell is the number of spanning frames among the 50 frames of the block.', '', '### First grid point sampled as spanning', '',
          '| run | Result | First grid point sampled as spanning / ns | Last earlier grid point not sampled as spanning / ns | Sampling step there / ns | Grid |', '|---|---|---:|---:|---:|---|']
    for name in order:
        if name not in runs:
            L.append(absent(name, 5))
            continue
        s = runs[name]['organisation']['first_sampled_spanning']
        L.append('| %s | %s | %s | %s | %s | %s |' % (name, SPAN_ZH[s['status']], fmt(s['first_sampled_spanning_point_ns'], 1), fmt(s['last_sampled_nonspanning_point_before_ns'], 1),
                                                    fmt(s['sampling_step_there_ns'], 1), 'union' if s['union_grid'] else '1 ns grid only'))
    L += ['', 'This is a sampled observation. Between any two adjacent grid points there may be brief spanning that was not sampled, so the two times in the table do not bound the true time of first occurrence; the sampling step only states how far apart these two grid points are. '
          '"No sampled grid point spanning" means that up to 349.5 ns no sampled grid point was spanning; it does not mean there was no brief spanning in between, nor that spanning cannot occur.', '',
          '### End state (B6, 300.5–349.5 ns)', '', '| run | Spanning frames /50 | Largest-component mean |', '|---|---:|---:|']
    for name in order:
        if name not in runs:
            L.append(absent(name, 2))
            continue
        e = runs[name]['organisation']['end_state']
        L.append('| %s | %d | %s |' % (name, e['P_frames_B6'], fmt(e['lcc_mean_B6'], 4)))
    L.append('')

    L += ['## Graph-definition sensitivity (section 5)', '', '### Block means of the largest component (aromatic graph)', '', '| run | ' + ' | '.join(BLOCK_NAMES) + ' | Primary window |', '|---|' + '---:|' * (len(BLOCK_NAMES) + 1)]
    for name in order:
        if name not in runs:
            L.append(absent(name, len(BLOCK_NAMES) + 1))
            continue
        o = runs[name]['aromatic_graph']
        L.append('| %s | %s | %s |' % (name, ' | '.join(fmt(o['lcc_block_mean'][b]) for b in BLOCK_NAMES), fmt(o['lcc_main_mean'])))
    L += ['', 'Per contrast, per block. The difference is this arm minus the A arm; the three numbers correspond to the three common starts; a missing start is shown as "—". The classification rules are in the pre-read note: first check whether the starts are complete, if complete check whether near the upper bound, classify only if neither.',
          '', '- "Near the upper bound" means that the block means on this graph of all three starts of both arms are not below %.2f. The raw values of these blocks (the table above and the qualified-graph block-mean table) and the differences are still listed; they just do not enter the two-graph direction classification; it does not mean that the two arms do not differ.' % res['definitions']['near_upper_bound_label'],
          '- "Two graphs in the same direction" does not count as two independent verifications. "Qualified graph same sign at three starts, aromatic graph did not reproduce this consistent direction" does not mean that the difference exists only in the qualified graph: unresolved does not mean no difference.',
          '- When the two arms are exchangeable, the same sign at all three starts has a chance of about one in eight in each direction, and about one in four in either direction combined. The same-sign label is descriptive only; the blocks share the same set of trajectories, are not independent repeats, and are not multiplied or voted on by number of occurrences.', '']
    for c in res['contrasts']:
        g = c['graph_sensitivity']
        missing = [x for x, ok in zip(c['starts'], c['paired']) if not ok]
        L += ['### %s: %s versus A (%s%s)' % (c['sequence'], ARM_ZH[c['arm']], CONTRAST_STATE_ZH[c['state']], '; missing ' + ', '.join(missing) if missing else ''), '',
              '| Block | Qualified-graph difference | Aromatic-graph difference | Classification |', '|---|---|---|---|']
        for b in BLOCK_NAMES:
            k = g['blocks'][b]
            L.append('| %s | %s | %s | %s |' % (b, signed(k['delta_qualified']), signed(k['delta_aromatic']), CATEGORY_ZH[k['category']]))
        if g['overall'] == 'INCOMPLETE_STARTS':
            L += ['', 'Whole contrast: incomplete starts. The upper bound is not assessed and no direction is judged; only the differences of the available starts are listed.', '']
        elif g['overall'] == 'ALL_BLOCKS_NEAR_UPPER_BOUND':
            L += ['', 'Whole contrast: all blocks near the upper bound; no direction summary is made; raw values and differences are above.', '']
        else:
            near = '; blocks near the upper bound, not entering the summary: ' + ', '.join(g['blocks_near_upper_bound']) if g['blocks_near_upper_bound'] else ''
            L += ['', 'Whole contrast, over the blocks not near the upper bound (%s): %s%s.' % (', '.join(g['blocks_classified']), CATEGORY_ZH[g['overall']], near), '']
    L += ['### Fixed display times on the fine grid', '', '| run | Graph | ' + ' | '.join('%g ns' % t for t in DISPLAY_NS) + ' |', '|---|---|' + '---:|' * len(DISPLAY_NS)]
    for name in order:
        if name not in runs:
            L.append(absent(name, len(DISPLAY_NS) + 1))
            continue
        d = runs[name]['aromatic_graph'].get('display')
        if d is None:
            L.append('| %s | no fine grid |' % name + ' — |' * len(DISPLAY_NS))
            continue
        L.append('| %s | qualified graph | %s |' % (name, ' | '.join(fmt(x) for x in d['lcc_qualified'])))
        L.append('| %s | aromatic graph | %s |' % (name, ' | '.join(fmt(x) for x in d['lcc_aromatic'])))
    L.append('')

    L += ['## Cross-component pre-contacts and their successors (section 6)', '', 'The pool only describes cross-component molecule pairs that already have an aromatic contact; it is not all collision opportunities or clustering pathways. The three sets of time pairs are reported separately and not compared with each other.', '']
    for grid_name in POOL_GRIDS:
        cells = POOL_WINDOWS[grid_name]
        L += ['### ' + POOL_ZH[grid_name], '', '| run | Window | Earlier-endpoint frames | Per-frame pool mean | ' + ' | '.join(OUTCOME_ZH[o] for o in OUTCOMES) + ' | Newly formed cross-component qualified edges | Of which earlier endpoint in pool |',
              '|---|---|---:|---:|' + '---:|' * len(OUTCOMES) + '---:|---:|']
        for name in order:
            for cell in cells:
                if name not in runs:
                    L.append('| %s | %s | %s | — |' % (name, cell, STATE_ZH[state[name]]) + ' — |' * (len(OUTCOMES) + 2))
                    continue
                c = runs[name]['pool'].get(grid_name, {}).get(cell)
                if c is None:
                    L.append('| %s | %s | no fine grid | — |' % (name, cell) + ' — |' * (len(OUTCOMES) + 2))
                    continue
                fr = c['outcome_fractions'] or [None] * 4
                L.append('| %s | %s | %d | %s | %s | %d | %s |' % (name, cell, c['start_frames'], fmt(c['pool_mean_per_frame'], 1), ' | '.join(fmt(x) for x in fr),
                                                               c['new_cross_component_edges'], fmt(c['from_pool_share'])))
        L.append('')
    L += ['Integer counts per block and per segment are in `POOL.tsv`.', '', '## Contact layout at pre-contact and successors (section 6.1, narrow supplementary analysis)', '',
          'Compares only the two classes that can enter the pool by definition: one edge, strict dual. The question it answers is: for the same molecule pair that already has an aromatic pre-contact but has not yet formed a qualified link, do the successors of these two classes differ; it does not answer how multi-edge layouts form networks. '
          'Reporting line: a run has a value in this window and class only with no fewer than %d start records; reported only if at least two starts have a value; if not enough, only the record counts are listed, the pool is not changed and the readings are not extended.' % res['definitions']['support_line'], '',
          '| Sequence | Arm | Time pairs | Window | Layout | Records per start | Reportable | Fractions of the four outcomes per start |', '|---|---|---|---|---|---|---|---|']
    for s in res['layout_support']:
        if s['outcome_fractions']:
            text = '; '.join('not estimable' if f is None else ' / '.join(fmt(x) for x in f) for f in s['outcome_fractions'])
        else:
            text = 'not estimable'
        L.append('| %s | %s | %s | %s | %s | %s | %s | %s |' % (s['sequence'], ARM_ZH[s['arm']], POOL_ZH[s['grid']], s['window'], CLASS_ZH[s['class']],
                                                             ' / '.join('—' if x is None else str(x) for x in s['start_records']), fmt(s['reportable']), text))
    L += ['', 'Order of the four outcomes: ' + ', '.join(OUTCOME_ZH[o] for o in OUTCOMES) + '. Temporal order is not a mediation relation.', '',
          '### Consistency diagnostic: the three classes that by definition should not enter the pool', '',
          'Two-by-two, three-edge and four-edge are by definition necessarily already qualified edges and do not appear in the pool. The following only checks this: records that appear are still listed and first investigated as a consistency problem of the contact definition and periodic handling; they are not a scientific reading. '
          'The record counts of every expected run and every set of time pairs are in `LAYOUT_CHECK.tsv`.', '']
    check = res['layout_consistency']
    read = [x for x in check if x['state'] == 'READ']
    odd = [x for x in read if not x['consistent_with_definition']]
    L.append('- Of the %d rows read (run × time pairs), %d rows have record counts of 0 in all three classes and %d rows not all 0; %d rows not read or without a fine grid.' % (len(read), len(read) - len(odd), len(odd), len(check) - len(read)))
    if odd:
        L += ['', '| run | Time pairs | Pool records | Two-by-two | Three-edge | Four-edge |', '|---|---|---:|---:|---:|---:|']
        for x in odd:
            L.append('| %s | %s | %d | %d | %d | %d |' % (x['run'], POOL_ZH[x['grid']], x['pool_records'], x['records']['TWO_BY_TWO'], x['records']['E3'], x['records']['E4']))
    L.append('')

    L += ['## Local readings and conformation (section 7)', '']
    for window, label in (('MAIN', 'Primary window (50.5–349.5 ns, 300 frames)'), ('E0', 'Early segment E0 (0.5–49.5 ns, 50 frames)')):
        L += ['### ' + label, '', '| run | Site 0 partners | Site 1 partners | Shared partners | Distinct partners | d mean / nm | ' + ' | '.join(COARSE_ZH[k] for k in COARSE)
              + ' | Identical (conditional) | Partial overlap (conditional) | Fully disjoint (conditional) | Frames with a definition |', '|---|' + '---:|' * (5 + len(COARSE) + 4)]
        for name in order:
            if name not in runs:
                L.append(absent(name, 5 + len(COARSE) + 4))
                continue
            o = runs[name]['local'][window]
            L.append('| %s | %s | %s | %s | %s | %s | %s | %s | %d |' % (
                name, fmt(o['mean']['n_site0']), fmt(o['mean']['n_site1']), fmt(o['mean']['n_shared']), fmt(o['mean']['union']), fmt(o['d_mean_nm'], 4),
                ' | '.join(fmt(o['coarse_fraction_all_peptides'][k]) for k in COARSE), ' | '.join(fmt(o['coarse_fraction_among_both'][k]) for k in COARSE[:3]),
                o['frames_with_both_site_peptides']))
        L.append('')
    L += ['The five classes are fractions of all peptides; the three "(conditional)" columns are fractions of the peptides with partners at both sites, averaged with equal weight over the frames where defined. "Fully disjoint" is not called "bridging". Histograms and joint distributions of partner counts and conformation are in `TABLES.npz`.', '',
          '### Site use within the same distance bin', '', 'The same distance bin is not the same conformation. Values per bin and per start are in `SAME_BIN.tsv`.', '',
          '| Sequence | Arm (versus A) | Window | Contrast state | Reportable bins in this arm | Reportable bins in the A arm | Bins reportable in both arms | Start rows listed |', '|---|---|---|---|---:|---:|---:|---:|']
    for s in res['same_bin_summary']:
        L.append('| %s | %s | %s | %s | %d | %d | %d | %d |' % (s['sequence'], ARM_ZH[s['arm']], s['window'], CONTRAST_STATE_ZH[s['state']], s['bins_reportable_in_arm'],
                                                              s['bins_reportable_in_A'], s['bins_reportable_in_both'], s['start_rows_listed']))
    L += ['', '## All contrasts relative to A (section 8)', '', 'The fixed eight contrasts are all in `CONTRASTS.tsv`: for each per-run numerical reading, the three same-start differences and whether they share a sign are listed; with incomplete starts only the differences of the available starts are listed and same sign is not judged. '
          '"Same sign" is only a description, not a test: when the two arms are exchangeable it has a chance of about one in eight in each direction, and about one in four in either direction combined. The blocks share the same set of trajectories, are not independent repeats, and are not multiplied or voted on by number of occurrences. '
          'Layout and organisation are only placed side by side; no mediation test is done.', '']
    (out / 'RESULTS.md').write_text('\n'.join(L) + '\n', encoding='utf-8')
    return out / 'RESULTS.md'


# ------------------------------------------------------------------ lock

def check_lock(lock_path, program_path=__file__):
    """Hard gate for the full computation. Any mismatch exits (exit code 3), at which point no array has yet been loaded."""
    def stop(why):
        sys.stderr.write('LOCK_GATE: %s — full read not executed. Before locking only --regress-only may be used.\n' % why)
        raise SystemExit(EXIT_NO_LOCK)
    if not lock_path or not Path(lock_path).is_file():
        stop('no lock file')
    try:
        lock = json.loads(Path(lock_path).read_bytes())
    except Exception:
        stop('lock file is not valid JSON')
    if lock.get('schema') != LOCK_SCHEMA or not lock.get('locked_utc'):
        stop('lock file format or locking time missing')
    note = Path(lock_path).resolve().parent / str(lock.get('read_note_file', ''))
    if not note.is_file() or file_sha(note) != lock.get('read_note_sha256'):
        stop('pre-read note does not match the sha registered in the lock')
    if file_sha(program_path) != lock.get('program_sha256'):
        stop('this program does not match the sha registered in the lock')
    return lock, note


# ------------------------------------------------------------------ regression (allowed before locking)

class Tally:
    def __init__(self):
        self.count, self.failures, self.max_error = {}, [], {}

    def check(self, kind, ok, where=''):
        c = self.count.setdefault(kind, [0, 0])
        c[0 if ok else 1] += 1
        if not ok and len(self.failures) < 200:
            self.failures.append({'check': kind, 'where': where})
        return ok

    def close(self, kind, a, b, where='', tol=1e-12):
        e = abs(float(a) - float(b))
        self.max_error[kind] = max(self.max_error.get(kind, 0.0), e)
        return self.check(kind, e <= tol, where)

    def report(self):
        return {'passed': int(sum(v[0] for v in self.count.values())), 'failed': int(sum(v[1] for v in self.count.values())),
                'by_check': {k: {'passed': v[0], 'failed': v[1]} for k, v in sorted(self.count.items())},
                'max_abs_error': self.max_error, 'failures': self.failures}


def regress_frames(tally, z, meta, tag):
    """Per-frame internal self-consistency, and the per-frame rows already checked against the signed-off summary. Only reproduces existing quantities."""
    n = int(z['comp_label'].shape[1])
    grid = Grid(z, np.arange(len(z['time_ps'])))
    kernel, cross = meta.get('kernel_rows'), meta.get('crosslayer_rows')
    have_rows = bool(kernel) and bool(cross) and len(kernel) == len(grid) == len(cross)
    tally.check('metadata_rows_present_one_per_frame', have_rows, tag)
    for i in range(len(grid)):
        where = '%s:frame_row_%d' % (tag, i)
        lab, sizes, ranks = grid.labels(i), grid.sizes(i), grid.ranks(i)
        u, v = grid.edge_uv(i)
        rebuilt = components(n, u, v)
        first = np.full(len(sizes), n, dtype=np.int64)
        np.minimum.at(first, lab, np.arange(n))
        tally.check('components_from_edges_equal_stored_labels', np.array_equal(first[lab], rebuilt), where)
        tally.check('label_counts_equal_stored_sizes', np.array_equal(np.bincount(lab, minlength=len(sizes)), sizes), where)
        tally.check('sizes_descending', bool((np.diff(sizes) <= 0).all()), where)
        tally.close('lcc_equals_largest_size_over_n', z['lcc'][i], sizes.max() / n, where, tol=1e-15)
        tally.check('P_equals_any_rank_positive', int(z['P'][i]) == int((ranks > 0).any()), where)
        a, b = grid._span('comp_ptr', i)
        tally.check('finite_equals_rank_zero', np.array_equal(z['comp_finite'][a:b], ranks == 0), where)
        keys = grid.keys(i)
        n0, n1, ns = site_counts_from_keys(keys, n)
        tally.check('site_counts_rebuilt_from_keys', np.array_equal(n0, z['n_site0'][i]) and np.array_equal(n1, z['n_site1'][i]) and np.array_equal(ns, z['n_shared'][i]), where)
        if not have_rows:
            continue
        ids, _ = grid.fold(i)
        edges = grid.edge_ids(i)
        union = n0 + n1 - ns
        ident, part, disj, one, none = (int(x) for x in coarse_counts(n0, n1, ns))
        c, k = cross[i], kernel[i]
        tally.check('crosslayer_E_A_E_G_I', c['E_A'] == len(ids) and c['E_G'] == len(edges) and c['I'] == int(np.isin(ids, edges, assume_unique=True).sum()), where)
        tally.check('crosslayer_coarse_layout_counts', (c['n_both_identical'], c['n_both_partial'], c['n_both_disjoint'], c['n_one_site'], c['n_no_site'])
                    == (ident, part, disj, one, none) and c['n_both_sites'] == ident + part + disj, where)
        tally.check('crosslayer_partnered_counts', c['n_partnered'] == int((union > 0).sum()) and c['n_unpartnered'] == int((union == 0).sum()), where)
        tally.check('kernel_pair_counts', k['residue_pair_count'] == len(keys) and k['molecule_pair_count'] == len(ids) and k['O_covered_peptides'] == int((union > 0).sum()), where)
        covered = union > 0
        if covered.any() and k['O_mean_covered_peptides'] is not None:
            tally.close('kernel_O_mean_covered', k['O_mean_covered_peptides'], float(np.mean(ns[covered] / union[covered])), where)


def regress_overlap(tally, z1, ze, tag):
    t1, te = z1['time_ps'].astype(np.float64), ze['time_ps'].astype(np.float64)
    g1, ge = Grid(z1, np.arange(len(t1))), Grid(ze, np.arange(len(te)))
    index = {float(t): i for i, t in enumerate(te)}
    shared = [(i, index[float(t)]) for i, t in enumerate(t1) if float(t) in index]
    tally.check('overlap_frame_count_50_or_51', len(shared) in (50, 51), tag)
    for i, j in shared:
        where = '%s:%.1f_ps' % (tag, t1[i])
        same = all(np.array_equal(z1[k][i], ze[k][j]) for k in ('P', 'lcc', 'comp_label', 'n_site0', 'n_site1', 'n_shared', 'box_nm', 'frame_index'))
        same = same and np.array_equal(z1['d_nm'][i], ze['d_nm'][j], equal_nan=True) and np.array_equal(z1['phi_deg'][i], ze['phi_deg'][j], equal_nan=True)
        same = same and np.array_equal(g1.keys(i), ge.keys(j)) and np.array_equal(g1.edge_ids(i), ge.edge_ids(j))
        same = same and np.array_equal(g1.sizes(i), ge.sizes(j)) and np.array_equal(g1.ranks(i), ge.ranks(j))
        tally.check('overlap_frames_identical', same, where)


def regress_blocks(tally, z1, signed, tag):
    """Spanning frame counts, largest-component block means, etc. of the six primary-window blocks, against the signed-off block-level values."""
    t = z1['time_ps'].astype(np.float64)
    rows = np.flatnonzero(t > 0)
    if not tally.check('grid_is_0.5_to_349.5_ns', len(rows) == GRID_FRAMES and np.array_equal(t[rows], 500.0 + 1000.0 * np.arange(GRID_FRAMES)), tag):
        return
    p, lcc = z1['P'][rows].astype(np.int64), z1['lcc'][rows].astype(np.float64)
    tally.check('signed_P_frames_six_blocks', [int(p[50 * k:50 * k + 50].sum()) for k in range(1, 7)] == list(signed['P_blocks']), tag)
    for k in range(1, 7):
        tally.close('signed_lcc_block_means', lcc[50 * k:50 * k + 50].mean(), signed['lcc_blocks'][k - 1], '%s:B%d' % (tag, k))
    tally.close('signed_lcc_main_window_mean', lcc[50:350].mean(), signed['lcc'], tag)
    tally.check('signed_P_frames_main_window', int(p[50:350].sum()) == signed['P_frames'], tag)
    tally.close('signed_lcc_first_50ns_mean', lcc[0:50].mean(), signed['lcc_first50'], tag)
    tally.check('signed_P_frames_companion_window', int(p[0:300].sum()) == signed['P_companion'], tag)


def regress(runs, collation_path):
    tally, per_run = Tally(), {}
    signed = {}
    if collation_path:
        signed = {r['run']: r for r in json.loads(Path(collation_path).read_bytes())['rows'] if r.get('P_blocks') is not None}
    for name, r in sorted(runs.items()):
        before = tally.report()
        tally.check('array_status_and_sha', r['status'] in GOOD_GRID and file_sha(r['npz']) == r['npz_sha256_in_meta'], name)
        z1 = load_npz(r['npz'])
        regress_frames(tally, z1, json.loads(Path(r['meta']).read_bytes()), name + ':grid')
        if name in signed:
            regress_blocks(tally, z1, signed[name], name)
        else:
            tally.check('signed_block_values_available', not collation_path, name)
        if r['early'] is not None:
            e = r['early']
            tally.check('array_status_and_sha', e['status'] in GOOD_FINE and file_sha(e['npz']) == e['npz_sha256_in_meta'], name + ':fine')
            ze = load_npz(e['npz'])
            regress_frames(tally, ze, json.loads(Path(e['meta']).read_bytes()), name + ':fine')
            regress_overlap(tally, z1, ze, name)
        after = tally.report()
        per_run[name] = {'passed': after['passed'] - before['passed'], 'failed': after['failed'] - before['failed'], 'fine_array': r['early'] is not None,
                         'signed_block_values': name in signed}
    report = tally.report()
    by_family = {}
    for name, r in per_run.items():
        f = by_family.setdefault(EXPECTED_RUNS[name]['family'], {'runs': 0, 'runs_with_fine_array': 0, 'passed': 0, 'failed': 0})
        f['runs'] += 1
        f['runs_with_fine_array'] += int(r['fine_array'])
        f['passed'] += r['passed']
        f['failed'] += r['failed']
    report.update(schema='p2-org-read-1b-regress-v2', runs=per_run, n_runs=len(per_run), by_family=by_family,
                  expected_runs_total=len(EXPECTED_RUNS), expected_runs_missing=[x for x in EXPECTED_RUNS if x not in per_run],
                  expected_runs_without_fine_array=[x for x in EXPECTED_RUNS if x in per_run and not per_run[x]['fine_array']],
                  collation=str(collation_path) if collation_path else None,
                  collation_sha256=file_sha(collation_path) if collation_path else None, program_sha256=file_sha(__file__),
                  new_statistics_computed=False)
    return report


# ------------------------------------------------------------------ entry point

def full(args):
    lock, note = check_lock(args.lock)                         # pass the lock first; no array has been read before this
    out = Path(args.out)
    need(not out.exists(), 'output_directory_exists:' + str(out))
    runs, notes, expected = admit(discover(args.arrays, args.early))     # runs outside the list, with mismatched identity or duplicated are refused here, before the output directory is created
    need(runs, 'no_admitted_run')
    out.mkdir(parents=True, exist_ok=False)
    results, tables = {}, {}
    for name, r in sorted(runs.items()):
        ze = load_npz(r['early']['npz']) if r['early'] is not None else None
        summary, tab = analyse_run(load_npz(r['npz']), ze)
        summary.update(family=r['family'], sequence=r['sequence'], arm=r['arm'], common_id=r['common_id'],
                       inputs={'grid_npz': r['npz'], 'grid_npz_sha256': r['npz_sha256'],
                               'fine_npz': r['early']['npz'] if r['early'] else None, 'fine_npz_sha256': r['early']['npz_sha256'] if r['early'] else None})
        results[name], tables[name] = summary, tab
    rows, summary = same_bin_rows(results, tables)
    payload = {'schema': SCHEMA, 'computed_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
               'read_note': {'file': note.name, 'sha256': lock['read_note_sha256']}, 'program_sha256': file_sha(__file__), 'lock': lock,
               'definitions': {'blocks_ns': {name: [a + 0.5, b - 0.5] for name, a, b in BLOCKS}, 'main_window_ns': [50.5, 349.5], 'companion_window_ns': [0.5, 299.5],
                               'size_bins': [list(b) for b in SIZE_BINS], 'near_upper_bound_label': NEAR_UPPER_BOUND,
                               'layout_masks': {k: list(v) for k, v in CLASS_MASKS.items()}, 'layout_classes_compared': list(POOL_CLASSES),
                               'outcomes': list(OUTCOMES), 'support_line': SUPPORT, 'd_bins': [0.0, 0.01, D_BINS], 'phi_bins': [-180.0, 5.0, PHI_BINS],
                               'partner_histogram_cap': PARTNER_CAP, 'expected_contrasts': [list(c) for c in EXPECTED_CONTRASTS],
                               'first_sampled_spanning': 'sampled observation; the two listed grid points do not bound the true first occurrence'},
               'expected_runs': expected, 'run_notes': notes, 'runs': results, 'contrasts': build_contrasts(results),
               'layout_support': layout_support(results), 'layout_consistency': layout_consistency(results),
               'same_bin_summary': summary, 'same_bin_rows': rows}
    np.savez_compressed(out / 'TABLES.npz', **{'%s|%s' % (name, k): v for name, tab in tables.items() for k, v in tab.items()})
    write_tables(out, payload)
    slim = dict(payload)
    slim['same_bin_rows'] = 'see SAME_BIN.tsv (%d rows)' % len(rows)
    with (out / 'RESULTS.json').open('x', encoding='utf-8') as fh:
        json.dump(slim, fh, ensure_ascii=False, sort_keys=True, allow_nan=False)
        fh.write('\n')
    render(out)
    print(json.dumps({'event': 'DONE', 'expected_runs': len(expected), 'runs_read': len(results),
                      'runs_not_read': [e['run'] for e in expected if e['run'] not in results], 'out': str(out)}, ensure_ascii=False))
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--arrays', nargs='*', default=[])
    p.add_argument('--early', nargs='*', default=[])
    p.add_argument('--regress-only', action='store_true')
    p.add_argument('--collation')
    p.add_argument('--report')
    p.add_argument('--lock')
    p.add_argument('--out')
    p.add_argument('--render')
    args = p.parse_args(argv)
    if args.render:
        print(render(args.render))
        return 0
    if args.regress_only:
        report = regress(discover(args.arrays, args.early), args.collation)
        if args.report:
            Path(args.report).write_text(json.dumps(report, ensure_ascii=False, indent=1, sort_keys=True) + '\n', encoding='utf-8')
        print(json.dumps({k: report[k] for k in ('passed', 'failed', 'n_runs', 'by_family', 'expected_runs_missing', 'max_abs_error')}, ensure_ascii=False))
        return 0 if report['failed'] == 0 else 1
    need(args.out, '--out is required for a full read')
    return full(args)


if __name__ == '__main__':
    sys.exit(main())

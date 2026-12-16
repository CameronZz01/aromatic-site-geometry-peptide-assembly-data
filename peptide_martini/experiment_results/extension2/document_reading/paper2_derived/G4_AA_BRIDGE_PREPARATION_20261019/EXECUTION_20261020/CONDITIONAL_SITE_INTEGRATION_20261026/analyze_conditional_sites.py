#!/usr/bin/env python3
"""Bounded saved-summary analysis; no trajectory, fitting or sampling decision."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path
import platform

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REFERENCE = BASE / 'STATUS_CHECK_M3_20261023/AA_BRIDGE_AVAILABLE11_INTEGRATION.json'
ACCEPTANCE = REFERENCE.with_name('ROOT_AVAILABLE11_INTEGRATION_CHECK.json')
REFERENCE_SHA = '0bd1dcff8f8974b9b01e8e00966131ed60d648958ae3ec42bf90bf124004cc08'
BIN_SHA = '3498379738871f0ffa443ae3f87f2f63a919a2ea14607172688e6af897ce978f'
TARGETS = ('n1', 'n2', 'I_site', 'U', 'A', 'O')
LAYERS = ('d', 'd_phi_a', 'd_phi_b')
WINDOWS = {'main': 29001, 'half_1': 14500, 'half_2': 14501}
GRIDS = ('primary', 'sensitivity')
MODELS = ('M2', 'M3')
CUTOFFS = ('0.60', '0.55', '0.65')


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pinned(path, expected):
    require(sha(path) == expected, 'source_changed:' + str(path))


def summary(values):
    a = np.asarray(values, float)
    return {'per_run': a.tolist(), 'mean': float(a.mean()),
            'min': float(a.min()), 'max': float(a.max())}


def contrast(k, w):
    k, w = np.asarray(k, float), np.asarray(w, float)
    diffs = w[:, None] - k[None, :]
    return {'KWW': summary(k), 'WKW': summary(w), 'WKW_minus_KWW': float(w.mean() - k.mean()),
            'cross_run_difference_envelope': [float(diffs.min()), float(diffs.max())],
            'nine_cross_run_differences_not_replicates': diffs.tolist(),
            'raw_range_relation': 'WKW_above' if w.min() > k.max() else
                                  ('WKW_below' if w.max() < k.min() else 'overlap')}


def standardize(ck, sk, cw, sw, joint=False):
    ck, sk, cw, sw = (np.asarray(x, float) for x in (ck, sk, cw, sw))
    require(ck.shape == sk.shape == cw.shape == sw.shape and ck.shape[0] == 3,
            'three_run_shapes')
    require(np.isfinite(ck).all() and np.isfinite(cw).all() and (ck >= 0).all() and (cw >= 0).all(),
            'invalid_counts')
    shape = ck.shape[1:]
    nk, nw = ck.reshape(3, -1).sum(1), cw.reshape(3, -1).sum(1)
    require((nk > 0).all() and (nw > 0).all(), 'empty_run_coverage')
    pk = (ck / nk.reshape((3,) + (1,) * len(shape))).mean(0)
    pw = (cw / nw.reshape((3,) + (1,) * len(shape))).mean(0)
    support = (ck > 0).all(0) & (cw > 0).all(0)
    overlap = np.minimum(pk, pw) * support
    z = float(overlap.sum())
    out = {'support_shape': list(shape), 'common_cells': int(support.sum()),
           'total_cells': support.size, 'support_flat_indices': np.flatnonzero(support).tolist(),
           'overlap_mass_Z': z, 'full_valid_count_KWW': nk.astype(int).tolist(),
           'full_valid_count_WKW': nw.astype(int).tolist()}
    out['full_peptide_frame_mean'] = contrast(sk.reshape(3, -1).sum(1) / nk,
                                            sw.reshape(3, -1).sum(1) / nw)
    if z == 0:
        out.update(estimable=False, reason='empty_six_run_common_support')
        return out
    q = overlap / z
    require(abs(q.sum() - 1) < 1e-12, 'unnormalized_q')
    mask = support.ravel()
    qflat = q.ravel()
    values, unadjusted = [], []
    for group, c, s, n in (('KWW', ck, sk, nk), ('WKW', cw, sw, nw)):
        cf, sf = c.reshape(3, -1), s.reshape(3, -1)
        cn = cf[:, mask].sum(1)
        values.append((sf[:, mask] / cf[:, mask]) @ qflat[mask])
        unadjusted.append(sf[:, mask].sum(1) / cn)
        out['retained_fraction_' + group] = (cn / n).tolist()
        out['support_count_' + group] = cn.astype(int).tolist()
        out['minimum_cell_count_' + group] = int(cf[:, mask].min())
    out.update(estimable=True, q=q.tolist(), standardized=contrast(*values),
               same_support_unadjusted=contrast(*unadjusted))
    if joint:
        require(len(shape) == 2, 'joint_requires_two_axes')
        qd = q.sum(1)
        keep = qd > 0
        baseline = []
        for c, s in ((ck, sk), (cw, sw)):
            cd, sd = (c * support).sum(2), (s * support).sum(2)
            baseline.append((sd[:, keep] / cd[:, keep]) @ qd[keep])
        out['same_support_d_baseline'] = contrast(*baseline)
        out['same_support_d_q'] = qd.tolist()
        dd = out['same_support_d_baseline']['WKW_minus_KWW']
        jd = out['standardized']['WKW_minus_KWW']
        out['joint_minus_same_support_d_delta'] = jd - dd
        out['abs_joint_minus_abs_same_support_d_delta'] = abs(jd) - abs(dd)
    return out


def validate_histogram(all_count, covered, count, total, contact):
    require(all_count.ndim == covered.ndim == 1 and count.shape == (len(all_count), 7), 'histogram_shape')
    for a in (all_count, covered, count):
        require(np.issubdtype(a.dtype, np.integer) and (a >= 0).all(), 'noninteger_or_negative_count')
    require(int(all_count.sum()) == total, 'all_count_lost')
    require((covered <= all_count).all(), 'covered_exceeds_all')
    require(int(covered.sum()) == contact['O_covered_peptide_frames'], 'covered_total_mismatch')
    require(np.array_equal(count[:, 5], covered) and np.array_equal(count[:, 6], covered), 'O_coverage_mismatch')
    require(all(np.array_equal(count[:, i], all_count) for i in range(5)), 'count_target_coverage_mismatch')


def validate_members(rows):
    expected = {f'g4aa_candidate__{s}__AA_C__N32__p{p}' for s in ('KWW', 'WKW') for p in (1, 2, 3)}
    require(len(rows) == 6 and {r['run_id'] for r in rows} == expected, 'six_original_AAC_members_required')
    for r in rows:
        require(r['aa_model'] == 'AA-C' and r['sequence'] in ('KWW', 'WKW') and
                r['packing_id'] in (1, 2, 3), 'source_identity_mismatch')


def load_sources():
    pinned(REFERENCE, REFERENCE_SHA)
    ref = json.loads(REFERENCE.read_text())
    receipt = json.loads(ACCEPTANCE.read_text())
    require(receipt['source_result_sha256'] == REFERENCE_SHA and receipt['AA_C_complete_runs'] == 6,
            'original_root_acceptance_missing')
    rows = [r for r in ref['runs'] if r['aa_model'] == 'AA-C']
    validate_members(rows)
    loaded, provenance = [], []
    for r in sorted(rows, key=lambda a: (a['sequence'], a['packing_id'])):
        path = BASE / r['source_dir']
        for name, pin in r['source_sha256'].items():
            pinned(path / name, pin)
        s = json.loads((path / 'RUN_SUMMARY.json').read_text())
        identity = json.loads((path / 'SOURCE_IDENTITY.json').read_text())
        audit = json.loads((path / 'ARRAY_CHECK.json').read_text())
        bins = json.loads((path / 'BIN_CONTRACT.json').read_text())
        require(identity['run_id'] == r['run_id'] and identity['sequence'] == r['sequence'] and
                identity['configuration'] == 'AA-C' and identity['n_peptides'] == 32 and
                not identity['engineering_fixture'], 'source_identity_mismatch')
        require(s['sequence'] == r['sequence'] and s['configuration'] == 'AA-C' and s['n_peptides'] == 32
                and s['production_ns'] == 300 and s['readout_complete'], 'incomplete_or_wrong_readout')
        require(audit['all_checks_match'] and audit['checked_frames'] == 29001, 'source_array_audit_failed')
        require(s['distributions']['sha256'] == r['source_sha256']['DISTRIBUTIONS.npz'], 'distribution_sha_mismatch')
        require(bins['source_sha256'] == BIN_SHA, 'bin_contract_changed')
        with np.load(path / 'DISTRIBUTIONS.npz', allow_pickle=False) as f:
            data = {k: f[k] for k in f.files if k.split('__')[0] in WINDOWS}
        require(set(bins['grids']) == set(GRIDS), 'wrong_grid_set')
        for win, nf in WINDOWS.items():
            require(s['windows'][win]['frames'] == nf, 'wrong_frame_count')
        loaded.append({'row': r, 'summary': s, 'bins': bins, 'data': data})
        provenance.append({k: r[k] for k in ('run_id', 'sequence', 'packing_id', 'source_dir', 'source_sha256')})
    return loaded, provenance, ref


def audit_sources(runs):
    checks = 0
    max_count_endpoint_error = 0.
    max_half_additivity_sum_error = 0.
    for run in runs:
        s, z, bins = run['summary'], run['data'], run['bins']
        for win, nf in WINDOWS.items():
            for model in MODELS:
                for cut in CUTOFFS:
                    contact = s['windows'][win]['mappings'][model]['contacts'][cut]
                    original = contact['means_equal_peptide_within_frame_then_equal_defined_frame']
                    totals = []
                    for grid in GRIDS:
                        for layer in LAYERS:
                            stem = f'{win}__{model}__{grid}__{layer}'
                            hs = stem + '__r' + cut.replace('.', 'p')
                            allc, cov, count, sums = (z[stem + '__all_count'], z[hs + '__covered_count'],
                                                     z[hs + '__site_finite_count'], z[hs + '__site_sum'])
                            validate_histogram(allc, cov, count, nf * 32, contact)
                            require(sums.shape == count.shape and np.isfinite(sums).all() and (sums >= 0).all(),
                                    'invalid_site_sums')
                            require(np.allclose(sums[:, 3], sums[:, 0] + sums[:, 1] - sums[:, 2], rtol=0, atol=1e-9),
                                    'histogram_union_identity')
                            require((sums[:, 5] <= count[:, 5] + 1e-8).all(), 'O_outside_unit_interval')
                            vals = sums.sum(0) / count.sum(0)
                            for ti, target in enumerate(TARGETS[:5]):
                                error = abs(vals[ti] - original[target])
                                max_count_endpoint_error = max(error, max_count_endpoint_error)
                                require(error < 1e-10, 'count_endpoint_regression_failed')
                            totals.append(sums.sum(0))
                            checks += 14
                    require(np.allclose(np.asarray(totals) / (nf * 32), totals[0] / (nf * 32),
                                        rtol=0, atol=1e-12), 'layer_target_sum_mismatch')
                    checks += 1
        for key, value in z.items():
            if key.startswith('main__'):
                halves = z[key.replace('main__', 'half_1__', 1)] + z[key.replace('main__', 'half_2__', 1)]
                if np.issubdtype(value.dtype, np.integer):
                    require(np.array_equal(value, halves), 'half_window_integer_additivity_failed')
                else:
                    # Integer site totals are exact. O / random expectation are sequential float sums;
                    # compare per-peptide-frame contributions, not a dimensionless effect threshold.
                    require(np.array_equal(value[:, :5], halves[:, :5]), 'half_window_site_count_additivity_failed')
                    error = float(np.max(np.abs(value - halves)))
                    max_half_additivity_sum_error = max(max_half_additivity_sum_error, error)
                    require(error / (WINDOWS['main'] * 32) < 1e-12, 'half_window_float_additivity_failed')
                checks += 1
    return {'checks': checks, 'max_count_endpoint_error': max_count_endpoint_error,
            'max_half_additivity_float_sum_error': max_half_additivity_sum_error,
            'max_half_additivity_per_peptide_frame_error': max_half_additivity_sum_error / (WINDOWS['main'] * 32),
            'scope': 'saved histogram counts/sums, original scalar regression, coverage and identities; not trajectory replay'}


def analyze(runs):
    output = []
    for win in WINDOWS:
        for model in MODELS:
            for grid in GRIDS:
                for cut in CUTOFFS:
                    cell = {'window': win, 'mapping': model, 'grid': grid, 'cutoff_nm': cut,
                            'targets': {}, 'run_order_KWW': [], 'run_order_WKW': []}
                    groups = [[r for r in runs if r['row']['sequence'] == seq] for seq in ('KWW', 'WKW')]
                    for seq, group in zip(('KWW', 'WKW'), groups):
                        cell['run_order_' + seq] = [r['row']['run_id'] for r in group]
                    for ti, target in enumerate(TARGETS):
                        t = {'coverage': 'U>0 peptide frames' if target == 'O' else 'all peptide frames', 'layers': {}}
                        originals = [[r['summary']['windows'][win]['mappings'][model]['contacts'][cut]
                                      ['means_equal_peptide_within_frame_then_equal_defined_frame'][target]
                                      for r in g] for g in groups]
                        t['original_equal_frame_endpoint'] = contrast(*originals)
                        for layer in LAYERS:
                            arrays = []
                            for group in groups:
                                cs, ss = [], []
                                for r in group:
                                    hs = f'{win}__{model}__{grid}__{layer}__r' + cut.replace('.', 'p')
                                    c, s = (r['data'][hs + '__site_finite_count'][:, ti], r['data'][hs + '__site_sum'][:, ti])
                                    if layer != 'd':
                                        axes = r['bins']['grids'][grid]['axes']
                                        shape = (axes[1][5], axes[2][5])
                                        c, s = c.reshape(shape), s.reshape(shape)
                                    cs.append(c); ss.append(s)
                                arrays += [np.asarray(cs), np.asarray(ss)]
                            layer_result = standardize(*arrays, joint=layer != 'd')
                            for seq in ('KWW', 'WKW'):
                                layer_result['full_valid_fraction_' + seq] = (
                                    np.array(layer_result['full_valid_count_' + seq]) / (WINDOWS[win] * 32)).tolist()
                            t['layers'][layer] = layer_result
                        cell['targets'][target] = t
                    for layer in LAYERS:
                        terms = {t: cell['targets'][t]['layers'][layer] for t in ('n1', 'n2', 'I_site', 'U')}
                        require(len({x['estimable'] for x in terms.values()}) == 1, 'count_support_inconsistent')
                        if all(x['estimable'] for x in terms.values()):
                            require(len({json.dumps(x['q']) for x in terms.values()}) == 1, 'count_weights_inconsistent')
                            for stat in ('standardized',) if layer == 'd' else ('standardized', 'same_support_d_baseline'):
                                for seq in ('KWW', 'WKW'):
                                    v = {t: np.array(x[stat][seq]['per_run']) for t, x in terms.items()}
                                    require(np.allclose(v['U'], v['n1'] + v['n2'] - v['I_site'], rtol=0, atol=1e-10),
                                            'standardized_union_identity')
                    output.append(cell)
    return output


def atomic_text(path, content):
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(content)
    tmp.replace(path)


def write_markdown(out):
    f = lambda x: f'{x:+.6f}'
    lines = ['# G4 AA-C first batch: partner use conditional on fixed geometry', '',
             'Generated UTC: ' + out['created_utc'], '',
             'Original KWW/WKW, 3 packings each, N32, 300 ns; consumes only the saved small files of the six accepted runs. Post-hoc empirical standardization; does not certify equilibrium, AA–CG compatibility or causal effects. Definitions in READING_NOTE.md. Per-run values, the descriptive envelope of the nine differences, all weights and coverage are in RESULTS.json.', '',
             '## Primary window: original estimate and d standardization', '',
             '|mapping|grid|cutoff/nm|original equal-frame ΔO|peptide-frame ΔO|d-standardized ΔO|run range after standardization|minimum support retention|',
             '|---|---|---:|---:|---:|---:|---|---:|']
    for c in out['comparisons']:
        if c['window'] != 'main': continue
        t = c['targets']['O']; x = t['layers']['d']
        if not x['estimable']: continue
        lines.append('|' + '|'.join([c['mapping'], c['grid'], c['cutoff_nm'],
            f(t['original_equal_frame_endpoint']['WKW_minus_KWW']), f(x['full_peptide_frame_mean']['WKW_minus_KWW']),
            f(x['standardized']['WKW_minus_KWW']), x['standardized']['raw_range_relation'],
            f"{min(x['retained_fraction_KWW'] + x['retained_fraction_WKW']):.3%}"]) + '|')
    lines += ['', '## O: same-support d baseline and adding one orientation angle', '',
              'Common support requires non-zero records in all six runs; the minimum bin count can be very small, and non-zero does not mean high precision. The original two grids and three cutoffs are all reported; the smallest residual is not picked.', '',
              '|window|mapping|grid|cutoff|layer|same-support d difference|joint difference|range|Z|minimum retention|minimum bin count|',
              '|---|---|---|---:|---|---:|---:|---|---:|---:|---:|']
    for c in out['comparisons']:
        for layer in LAYERS[1:]:
            x = c['targets']['O']['layers'][layer]
            if not x['estimable']: continue
            lines.append('|' + '|'.join([c['window'], c['mapping'], c['grid'], c['cutoff_nm'], layer,
                f(x['same_support_d_baseline']['WKW_minus_KWW']), f(x['standardized']['WKW_minus_KWW']),
                x['standardized']['raw_range_relation'], f"{x['overlap_mass_Z']:.6f}",
                f"{min(x['retained_fraction_KWW'] + x['retained_fraction_WKW']):.3%}",
                str(min(x['minimum_cell_count_KWW'], x['minimum_cell_count_WKW']))]) + '|')
    lines += ['', '## Site counts: main cutoff, primary grid, same-support d difference → joint difference', '',
              '|window|mapping|layer|n1|n2|I_site|U|A|', '|---|---|---|---:|---:|---:|---:|---:|']
    for c in out['comparisons']:
        if c['grid'] != 'primary' or c['cutoff_nm'] != '0.60': continue
        for layer in LAYERS[1:]:
            vals = []
            for target in TARGETS[:5]:
                x = c['targets'][target]['layers'][layer]
                vals.append('not estimable' if not x['estimable'] else f(x['same_support_d_baseline']['WKW_minus_KWW']) +
                            ' → ' + f(x['standardized']['WKW_minus_KWW']))
            lines.append('|' + '|'.join([c['window'], c['mapping'], layer] + vals) + '|')
    lines += ['', 'Count targets use all peptide frames, O only peptide frames with U>0; denominators cannot be mixed for an algebraic interpretation. The count layer still satisfies U=n1+n2−I_site.', '',
              '## Verification and status', '',
              f"The identities and SHA of the six original sources passed checking; saved aggregates verified on {out['source_audit']['checks']} items. Maximum regression difference of the count endpoints {out['source_audit']['max_count_endpoint_error']:.3g}.",
              'The computed results await independent re-check and ROOT acceptance. The original NOT_ASSESSED/UNKNOWN is unchanged; this round did not decode trajectories, access remote hosts or add MD.', '']
    atomic_text(HERE / 'RESULTS.md', '\n'.join(lines))


def main():
    runs, pins, _ = load_sources()
    audit = audit_sources(runs)
    comparisons = analyze(runs)
    out = {'schema': 'g4-aac-first-batch-conditional-sites-v1',
           'created_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
           'reading_note_sha256': sha(HERE / 'READING_NOTE.md'), 'code_sha256': sha(__file__),
           'reference_sha256': REFERENCE_SHA, 'reference_acceptance_sha256': sha(ACCEPTANCE),
           'software': {'python': platform.python_version(), 'numpy': np.__version__},
           'status': 'COMPUTED_PENDING_INDEPENDENT_REVIEW_AND_ROOT_ACCEPTANCE',
           'n_runs': 6, 'n_cells': len(comparisons), 'n_target_layers': len(comparisons) * len(TARGETS) * len(LAYERS),
           'post_hoc': True, 'trajectory_decoded': False, 'new_MD': False,
           'sampling_status': 'NOT_ASSESSED', 'AA_CG_compatibility': 'UNKNOWN',
           'sources': pins, 'source_audit': audit, 'comparisons': comparisons}
    atomic_text(HERE / 'RESULTS.json', json.dumps(out, ensure_ascii=False, indent=2, allow_nan=False) + '\n')
    write_markdown(out)
    print(json.dumps({'n_runs': 6, 'cells': len(comparisons), 'audit': audit, 'result_sha256': sha(HERE / 'RESULTS.json')}))


if __name__ == '__main__':
    main()

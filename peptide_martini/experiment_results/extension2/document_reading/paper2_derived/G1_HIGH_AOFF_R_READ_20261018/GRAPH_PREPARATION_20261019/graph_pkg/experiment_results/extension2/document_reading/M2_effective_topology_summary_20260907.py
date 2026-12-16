"""Bounded local verification of nine saved M2 TPR topology excerpts.

No network, GROMACS invocation, file writes, trajectory reads, or authority changes.
This parser deliberately accepts the one observed dump/ITP schema, not arbitrary FFs.
"""
import base64
from collections import Counter
from decimal import Decimal
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import struct

ROOT = Path(__file__).resolve().parent
CAPTURE = "paper2_M2_effective_TPR_topology_read_2026-09-07.json.gz.b64"
SOURCE = "paper2_M2_true_topology_source_check_2026-09-07.json"
NUM = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False,
                      separators=(",", ":"), allow_nan=False).encode()


def display_check(token, expected):
    """Round only to the recorded mixed/single precision, then dump display precision."""
    expected_float32 = struct.unpack("f", struct.pack("f", expected))[0]
    resolution = float(Decimal(10) ** Decimal(token).as_tuple().exponent)
    tolerance = 0.500001 * resolution + 1e-12
    error = abs(float(token) - expected_float32)
    require(math.isfinite(float(token)) and error <= tolerance,
            f"parameter_ne_display_precision:{token}:{expected}:{error}:{tolerance}")
    return {"itp_transformed_value": expected, "expected_float32": expected_float32,
            "dump_token": token, "abs_error_vs_float32": error, "tolerance": tolerance}


def sections(text):
    result, current = {}, None
    for raw in text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        match = re.fullmatch(r"\[\s*(\w+)\s*\]", line)
        if match:
            current = match.group(1)
            require(current not in result, "repeated_itp_section:" + current)
            result[current] = []
        else:
            require(current is not None, "itp_data_before_section")
            result[current].append(line.split())
    return result


def parse_moltypes(text):
    markers = list(re.finditer(r"(?m)^   moltype \((\d+)\):\n      name=\"([^\"]+)\"", text))
    require(len(markers) == 4, "moltype_count_ne_4")
    return {m.group(2): text[m.start():markers[i + 1].start() if i + 1 < len(markers) else len(text)]
            for i, m in enumerate(markers)}


def parse_atoms(text):
    physics = {}
    for m in re.finditer(r"atom\[\s*(\d+)\]=\{type=([^}]+)\}", text):
        fields = dict(re.findall(r"(\w+)=\s*([^,}]+)", "type=" + m.group(2)))
        physics[int(m.group(1))] = {k: v.strip() for k, v in fields.items()}
    names = {int(i): name for i, name in re.findall(r'atom\[(\d+)\]=\{name="([^"]+)"\}', text)}
    types = {int(i): (a, b) for i, a, b in re.findall(r'type\[(\d+)\]=\{name="([^"]+)",nameB="([^"]+)"\}', text)}
    residues = {int(i): (name, int(nr)) for i, name, nr in re.findall(r'residue\[(\d+)\]=\{name="([^"]+)", nr=(\d+),', text)}
    require(set(physics) == set(names) == set(types) == set(range(len(physics))), "atom_row_domain_ne")
    result = []
    for i in range(len(physics)):
        row = physics[i]
        require(types[i][0] == types[i][1] and row['type'] == row['typeB'], "atom_A_B_type_ne")
        require(row['m'] == row['mB'] and row['q'] == row['qB'], "atom_A_B_m_q_ne")
        require(row['ptype'] == 'Atom', "unexpected_particle_role")
        residue, nr = residues[int(row['resind'])]
        result.append({"atom_id_1based": i + 1, "type_index": int(row['type']),
                       "native_type": types[i][0], "atomname": names[i],
                       "resname": residue, "resnr": nr, "mass": float(row['m']),
                       "charge": float(row['q']), "particle_role": row['ptype']})
    return result


def parse_parameters(text):
    require(re.findall(r"(?m)^\s+atnr=(\d+)\s*$", text) == ['6'], 'atnr_ne6')
    params = {}
    for number, family, tail in re.findall(r"functype\[(\d+)\]=(\w+), ([^\n]+)", text):
        require(int(number) not in params, "duplicate_functype")
        fields = dict(re.findall(r"(\w+)=\s*(" + NUM + ")", tail))
        params[int(number)] = (family, fields)
    require(len(params) == 46, "ff_parameter_rows_ne46")
    return params


def interactions(text, params):
    data = []
    for number, pindex, family, indices, tail in re.findall(
            r"(?m)^\s+(\d+) type=(\d+) \((\w+)\)((?:\s+\d+)+)\s+([A-Za-z]\w*=.*)$", text):
        idx = [int(x) + 1 for x in indices.split()]
        fields = dict(re.findall(r"(\w+)=\s*(" + NUM + ")", tail))
        require(params[int(pindex)] == (family, fields), "inline_parameter_ne_table")
        data.append({"atoms_1based": idx, "family": family, "parameters": fields})
    return data


def verify_record(row, binding, prior, excerpt):
    require(row['sequence'] == binding['sequence'], "sequence_ne_binding")
    require(row['registry_long_tpr_state'] == binding['registry_long_tpr_state'] == 'absent', "historical_state_ne")
    for name, item in row['files'].items():
        require({k: item[k] for k in ('path', 'size', 'sha256')} ==
                {k: prior['files'][name][k] for k in ('path', 'size', 'sha256')}, "source_capture_ne:" + name)
    for name, item in row['sources'].items():
        raw = item['text'].encode()
        require(len(raw) == item['size'] and sha(raw) == item['sha256'], "source_text_identity_ne:" + name)
        require(item['text'] == prior['files'][name]['text'], "source_text_ne_prior")
    for name, tpr in binding['tpr'].items():
        actual = row['files'][name]
        require(actual['path'] == '<node>/runs_panel38/' + tpr['relpath'], "tpr_path_ne")
        require((actual['size'], actual['sha256']) == (tpr['size'], tpr['sha256']), "tpr_identity_ne")
    hashes = {name: item['sha256'] for name, item in row['files'].items()}
    hashes['md_600.tpr'] = None  # Explicit original registry epoch, not fallback.
    require(sha(canonical(hashes)) == row['topology_source_digest'] == binding['topology_source_digest'] ==
            prior['prior_analysis_topology_source_digest'], "historical_source_digest_ne")
    dump = row['dump']
    require(dump['argv'] == [binding['_gmx_path'], 'dump', '-s', row['files']['md.tpr']['path'], '-param'], "argv_ne")
    require(dump['returncode'] == 0 and dump['cwd'] == '/root', "dump_execution_ne")
    require(sha(dump['stderr'].encode()) == dump['stderr_sha256'], "stderr_digest_ne")
    require(sha(excerpt.encode()) == dump['topology_excerpt_sha256'], "excerpt_digest_ne")
    require(re.findall(r'bIntermolecularInteractions\s*=\s*(\w+)', excerpt) == ['false'],
            'explicit_intermolecular_interaction_list_present')
    moltypes = parse_moltypes(excerpt)
    require(set(moltypes) == {'PEP_A', 'W', 'NA+', 'CL-'}, "moltype_names_ne")
    atoms = {name: parse_atoms(txt) for name, txt in moltypes.items()}
    pep = atoms['PEP_A']
    itp = sections(row['sources']['PEP_A.itp']['text'])
    require(itp['moleculetype'] == [['PEP_A', '1']], "nrexcl_ne1")
    require(len(pep) == len(itp['atoms']) == 11, "peptide_atoms_ne11")
    for observed, source in zip(pep, itp['atoms']):
        require(len(source) in (7, 8), "unexpected_itp_atom_columns")
        expected = (int(source[0]), source[1], int(source[2]), source[3], source[4], float(source[6]))
        actual = (observed['atom_id_1based'], observed['native_type'], observed['resnr'],
                  observed['resname'], observed['atomname'], observed['charge'])
        require(actual == expected, "atom_identity_ne_source")
        observed['mass_source_validation'] = 'TPR_RESOLVED_DEFAULT_NO_EXPLICIT_ITP_MASS'
        if len(source) == 8:
            require(observed['mass'] == float(source[7]), "explicit_mass_ne")
            observed['mass_source_validation'] = 'ITP_EXPLICIT_MATCH'
    params = parse_parameters(excerpt)
    effective = interactions(moltypes['PEP_A'], params)
    specifications = [('bonds', 'BONDS', 2, 1, ('b0A', 'cbA'), ('b0B', 'cbB'), 6),
                      ('angles', 'G96ANGLES', 3, 2, ('thA', 'ctA'), ('thB', 'ctB'), 9),
                      ('dihedrals', 'IDIHS', 4, 2, ('xiA', 'cxA'), ('xiB', 'cxB'), 2),
                      ('constraints', 'CONSTR', 2, 1, ('dA',), ('dB',), 6)]
    comparisons = []
    for section, family, n, func, akeys, bkeys, count in specifications:
        observed = [x for x in effective if x['family'] == family]
        require(len(observed) == len(itp[section]) == count, "interaction_count_ne:" + family)
        for actual, source in zip(observed, itp[section]):
            require(actual['atoms_1based'] == list(map(int, source[:n])) and int(source[n]) == func,
                    "interaction_atom_or_function_ne:" + family)
            expected = list(map(float, source[n + 1:]))
            if family == 'G96ANGLES':
                expected[0] = math.cos(math.radians(expected[0]))
            require(len(expected) == len(akeys), "source_parameter_arity_ne")
            checks = {key: display_check(actual['parameters'][key], value)
                      for keys in (akeys, bkeys) for key, value in zip(keys, expected)}
            comparisons.append({**actual, 'source_itp_row': source, 'display_precision_checks': checks})
    counts = dict(re.findall(r"(?m)^      ([^\n:]+):\n         nr: (\d+)", moltypes['PEP_A']))
    required_zero_names = {'Proper Dih.', 'Position Rest.', 'Flat-b. P-R.',
                           'Virtual site 1', 'Virtual site 2', 'Virt. site 2fd',
                           'Virtual site 3', 'Virt. site 3fd', 'Vir. site 3fad',
                           'Vir. site 3out', 'Virt. site 4fd', 'Vir. site 4fdn', 'Virtual site N'}
    require(required_zero_names <= set(counts), 'required_interaction_header_absent')
    expected_nonzero = {'Bond': 18, 'G96Angle': 36, 'Improper Dih.': 10, 'Constraint': 18}
    require({key: int(value) for key, value in counts.items() if int(value)} == expected_nonzero,
            "additional_or_missing_interaction_family")
    # nr counts flattened [parameter-type, atoms...] entries, not physical interactions.
    require(len(effective) == 23, "interaction_object_count_ne23")
    bonds = [x['atoms_1based'] for x in effective if x['family'] in ('BONDS', 'CONSTR')]
    expected_exclusions = {i: {i} for i in range(1, 12)}
    for left, right in bonds:
        expected_exclusions[left].add(right)
        expected_exclusions[right].add(left)
    observed_exclusions = {int(i) + 1: {int(x) + 1 for x in tail.split(', ')}
                           for i, tail in re.findall(r'excls\[(\d+)\]\[num=\d+\]=\{([^}]+)\}', moltypes['PEP_A'])}
    require(observed_exclusions == expected_exclusions, "exclusions_ne_nrexcl1_source_graph")
    type_names = {}
    for atom in [a for rows in atoms.values() for a in rows]:
        index, name = atom['type_index'], atom['native_type']
        require(index not in type_names or type_names[index] == name, "type_index_name_collision")
        type_names[index] = name
    require(set(type_names) == set(range(6)) and set(type_names.values()) == {'Qd', 'Qa', 'C3', 'SC4', 'Nda', 'P4'},
            "native_type_domain_ne6")
    require(atoms['W'][0]['native_type'] == 'P4', "water_native_type_neP4")
    matrix = {}
    for i in range(6):
        for j in range(6):
            family, fields = params[6 * i + j]
            require(family == 'LJ_SR' and set(fields) == {'c6', 'c12'}, "LJ_matrix_shape_ne")
            matrix[f'{type_names[i]}::{type_names[j]}'] = fields
    molecule_counts = {name: int(n) for name, n in re.findall(r'moltype\s*=\s*\d+ "([^"]+)"\s+#molecules\s*=\s*(\d+)', excerpt)}
    source_counts = {name: int(n) for name, n in sections(row['sources']['topol.top']['text'])['molecules']}
    require(source_counts == molecule_counts and molecule_counts['PEP_A'] == 1200, "molecule_counts_ne_source")
    angle_references = []
    for item in comparisons:
        if item['family'] == 'G96ANGLES' and float(item['source_itp_row'][4]) == 100:
            nodes = [pep[i - 1] for i in item['atoms_1based']]
            center = nodes[1]
            side = nodes[0] if nodes[0]['atomname'] == 'SC1' else nodes[2]
            other = nodes[2] if nodes[0]['atomname'] == 'SC1' else nodes[0]
            require(center['atomname'] == other['atomname'] == 'BB' and side['atomname'] == 'SC1', 'angle_roles_ne')
            require(center['resnr'] == side['resnr'], 'angle_sidechain_wrong_residue')
            expected_reference = center['resnr'] + 1 if center['resnr'] == 1 else center['resnr'] - 1
            require(other['resnr'] == expected_reference, 'angle_reference_direction_ne')
            angle_references.append({'atoms_1based': item['atoms_1based'], 'center_resnr': center['resnr'],
                                     'center_resname': center['resname'], 'reference_resnr': other['resnr'],
                                     'reference_direction': 'successor' if center['resnr'] == 1 else 'predecessor',
                                     'angle_target_degrees': 100, 'ct': 25})
    require(len(angle_references) == 3, 'angle_reference_count_ne3')
    content = {'atoms': pep, 'interactions': effective,
               'exclusions': {str(k): sorted(v) for k, v in observed_exclusions.items()},
               'backbone_sidechain_100deg_reference': angle_references}
    check_rows = [c for item in comparisons for c in item['display_precision_checks'].values()]
    return {'run_id': row['run_id'], 'sequence': row['sequence'], 'source_identity': row['files'],
            'main_tpr_digest': row['files']['md.tpr']['sha256'],
            'topology_excerpt_sha256': dump['topology_excerpt_sha256'],
            'full_stdout_sha256_recorded_not_recomputed_locally': dump['stdout_sha256'],
            'full_stdout_size': dump['stdout_size'],
            'peptide_mass': sum(a['mass'] for a in pep), 'peptide_charge': sum(a['charge'] for a in pep),
            'effective_object_counts': dict(Counter(x['family'] for x in effective)),
            'all_other_interaction_nr_zero': True,
            'required_zero_nr': {k: int(v) for k, v in counts.items() if k in ('Proper Dih.', 'Position Rest.', 'Flat-b. P-R.') or 'site' in k},
            'per_object_source_checks_passed': len(comparisons),
            'parameter_value_checks_passed': len(check_rows),
            'parameter_display_comparison': 'expected float32; half printed last-place unit + 1e-12',
            'max_G96_cos_abs_error_vs_float32': max(c['abs_error_vs_float32'] for item in comparisons
                                                   if item['family'] == 'G96ANGLES'
                                                   for key, c in item['display_precision_checks'].items() if key.startswith('th')),
            'molecule_counts': molecule_counts, 'type_index_to_native_name': type_names,
            'LJ_matrix_named': matrix, 'water': atoms['W'],
            '_peptide_content': content, 'peptide_content_digest': sha(canonical(content))}


def main():
    encoded = (ROOT / CAPTURE).read_bytes()
    raw = gzip.decompress(base64.b64decode(encoded, validate=False))
    data = json.loads(raw)
    source_raw = (ROOT / SOURCE).read_bytes()
    source = json.loads(source_raw)
    require(sha(source_raw) == data['binding']['source_capture_sha256'], 'source_capture_digest_ne')
    require(data['hostname'] == data['binding']['hostname'] == source['hostname'] and
            data['boot_id'] == data['binding']['boot_id'] == source['boot_id'], 'host_boot_ne')
    require(data['gmx']['path'] == data['binding']['gmx']['path'] and
            data['gmx']['sha256'] == data['binding']['gmx']['sha256'], 'gmx_binding_ne')
    bindings = {r['run_id']: {**r, '_gmx_path': data['gmx']['path']} for r in data['binding']['runs']}
    priors = {r['run_id']: r for r in source['runs']}
    expected = {f'runs_panel38/cg_{s}_martini21_path_s{r}' for s in ('KFF', 'FKF', 'FFK') for r in (1, 2, 3)}
    require(set(bindings) == set(priors) == {r['run_id'] for r in data['records']} == expected, 'run_domain_ne9')
    rows = [verify_record(r, bindings[r['run_id']], priors[r['run_id']],
                          data['topology_excerpts_by_sha256'][r['dump']['topology_excerpt_sha256']])
            for r in data['records']]
    reference_matrix = rows[0]['LJ_matrix_named']
    require(all(r['LJ_matrix_named'] == reference_matrix for r in rows), 'named_LJ_matrices_not_equal')
    per_sequence = {}
    for seq in ('KFF', 'FKF', 'FFK'):
        chosen = [r for r in rows if r['sequence'] == seq]
        require(len({r['peptide_content_digest'] for r in chosen}) == 1, 'within_sequence_peptide_parameters_drift')
        per_sequence[seq] = {'replicates': 3, 'peptide_content_digest': chosen[0]['peptide_content_digest'],
                             'peptide_mass': chosen[0]['peptide_mass'], 'peptide_charge': chosen[0]['peptide_charge'],
                             'peptide_content': chosen[0]['_peptide_content']}
    for row in rows:
        del row['_peptide_content']
        row['named_LJ_matrix_digest'] = sha(canonical(row.pop('LJ_matrix_named')))
    output = {'schema': 'M2-effective-topology-local-summary-v0.1', 'status': 'NINE_MAIN_TPR_PEPTIDE_SOURCE_COMPARISONS_PASS',
              'input': {'file': CAPTURE, 'encoded_file_sha256': sha(encoded), 'decoded_json_sha256': sha(raw),
                        'source_capture_file': SOURCE, 'source_capture_sha256': sha(source_raw)},
              'binding': data['binding'], 'gmx': data['gmx'], 'source_read_utc': data['utc'],
              'runs': rows, 'sequence_summary': per_sequence,
              'named_6x6_LJ_matrix_identical_across_nine': True, 'LJ_matrix_named': reference_matrix,
              'SC4_SC4_effective': reference_matrix['SC4::SC4'],
              'limits': ['Only main-window md.tpr was decoded; md_600.tpr identity was checked but its topology not decoded.',
                         'Full stdout was hashed remotely but not retained locally; excerpt and embedded source bytes rehashed locally.',
                         'ITP atoms have no explicit masses; reported masses are actual TPR resolutions, not independent FF-include mass validation.',
                         'G96 thA/thB are cos(theta0); comparisons use float32 and exact displayed rounding precision.',
                         'nr is flattened integer-array length, not number of interaction objects.',
                         'gmx SHA and specified stable process environment bound; entire runtime not requalified.',
                         'Equal named LJ coefficients do not mean equal realized total interaction energy, geometry, density or trajectory dynamics.',
                         'No MD, network, B2 access, timer actions, or production-qualification changes.']}
    print(json.dumps(output, ensure_ascii=False, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()

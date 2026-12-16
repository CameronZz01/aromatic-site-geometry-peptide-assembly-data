"""AA-F residue-name representation adapter; original chemical math is unchanged."""
import hashlib
import json

BASE = {'K': 'LYS', 'F': 'PHE', 'W': 'TRP'}
RINGS = {'PHE': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'),
         'TRP': ('CG', 'CD1', 'CD2', 'NE1', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2')}


def normalize_atoms(atoms, sequence):
    if sequence not in ('KFF', 'FKF', 'FFK', 'KWW', 'WKW', 'WWK'):
        raise ValueError('AA_F_exact_original_sequence')
    if not atoms or {a['resid'] for a in atoms} != {1, 2, 3}:
        raise ValueError('AA_F_exact_three_residue_indices')
    if [a['id'] for a in atoms] != list(range(1, len(atoms) + 1)):
        raise ValueError('AA_F_native_ordered_atom_ids')
    mapping = {}
    for resid, letter in enumerate(sequence, 1):
        expected = BASE[letter]
        current = {a['resname'] for a in atoms if a['resid'] == resid}
        allowed = {expected}
        if resid == 1:
            allowed.add('N' + expected)
        if resid == 3:
            allowed.add('C' + expected)
        if len(current) != 1 or not current <= allowed:
            raise ValueError('AA_F_terminal_resname_position_or_chemistry:' + str(resid))
        mapping[resid] = {'native': next(iter(current)), 'canonical': expected}
        names = [a['name'] for a in atoms if a['resid'] == resid]
        required = RINGS.get(expected, ())
        if any(names.count(name) != 1 for name in required):
            raise ValueError('AA_F_exact_ring_atom_inventory:' + str(resid))
    normalized = [{**a, 'resname': mapping[a['resid']]['canonical']} for a in atoms]
    # Every other field, native order and each atom dictionary remain exact.
    if [{k: v for k, v in a.items() if k != 'resname'} for a in normalized] != [
            {k: v for k, v in a.items() if k != 'resname'} for a in atoms]:
        raise ValueError('AA_F_alias_changed_non_name_fields')
    return normalized, mapping


def install(reader, sequence, progress):
    original = reader.transport.consumer.aa_chemical
    cache, events = {}, []

    def adapted(atoms, whole):
        # Original reader holds each bound native-template object for the whole
        # unit. Cache only the verified metadata copy, never coordinates/results.
        key = id(atoms)
        if key not in cache:
            normalized, mapping = normalize_atoms(atoms, sequence)
            cache[key] = (atoms, normalized)
            record = {'sequence': sequence, 'resname_mapping': mapping, 'n_atoms': len(atoms),
                      'ordered_native_atoms_sha256': hashlib.sha256(json.dumps(atoms, sort_keys=True, separators=(',', ':')).encode()).hexdigest(),
                      'only_resname_changed': True, 'coordinates_changed': False}
            events.append(record)
            progress('AA_F_terminal_resname_alias_VERIFIED', **record)
        else:
            if cache[key][0] is not atoms:
                raise ValueError('AA_F_atom_identity_cache_collision')
        return original(cache[key][1], whole)

    reader.transport.consumer.aa_chemical = adapted
    return events

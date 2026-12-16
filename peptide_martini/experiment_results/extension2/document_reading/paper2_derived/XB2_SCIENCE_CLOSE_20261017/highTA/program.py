import hashlib,json
NODE='xb2'
HOST='<node-host>'
MODEL='M2'
MODEL_LABEL='Martini-2.1'
N=1200
ITP_NAME='PEP_A.itp'
SITE_TABLE={'PHE': ['SC1', 'SC2', 'SC3'], 'TYR': ['SC1', 'SC2', 'SC3'], 'TRP': ['SC1', 'SC2', 'SC3', 'SC4']}
AA3={'A': 'ALA', 'C': 'CYS', 'D': 'ASP', 'E': 'GLU', 'F': 'PHE', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'K': 'LYS', 'L': 'LEU', 'M': 'MET', 'N': 'ASN', 'P': 'PRO', 'Q': 'GLN', 'R': 'ARG', 'S': 'SER', 'T': 'THR', 'V': 'VAL', 'W': 'TRP', 'Y': 'TYR'}
RECEIPT_SCHEMA='first-paper-b3-run-receipt-v0.1'
SEED_MANIFEST_DIGEST='d0f2c871eba0a3d12a7e76a27ed1e8b60b59cba73eafc96b68f2b17163bff36e'
SCOPE='XB2_M2_TETRA6H_HIGH_A_highTA'
BINDINGS=[{'run': 'SKFF_r1', 'run_id': 'runs_tetra6h/cg_SKFF_martini21_path_r1', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SKFF/r1', 'sequence': 'SKFF', 'replicate': 'r1', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SKFF_martini21_path_s828848647', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SKFF_martini21_path_s828848647', 'seeds': {'genion_seed': 1837126918, 'insert_seed': 828848647, 'npt_ld_seed': 503546506, 'nvt_ld_seed': 1343958894, 'production_ld_seed': 1701812175, 'velocity_seed': 1755984074}, 'site_counts': [3, 3]}, {'run': 'SKFF_r2', 'run_id': 'runs_tetra6h/cg_SKFF_martini21_path_r2', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SKFF/r2', 'sequence': 'SKFF', 'replicate': 'r2', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SKFF_martini21_path_s122106961', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SKFF_martini21_path_s122106961', 'seeds': {'genion_seed': 757788224, 'insert_seed': 122106961, 'npt_ld_seed': 751618342, 'nvt_ld_seed': 974430544, 'production_ld_seed': 883734399, 'velocity_seed': 1425506688}, 'site_counts': [3, 3]}, {'run': 'SKFF_r3', 'run_id': 'runs_tetra6h/cg_SKFF_martini21_path_r3', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SKFF/r3', 'sequence': 'SKFF', 'replicate': 'r3', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SKFF_martini21_path_s1557046742', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SKFF_martini21_path_s1557046742', 'seeds': {'genion_seed': 1312781965, 'insert_seed': 1557046742, 'npt_ld_seed': 1915929249, 'nvt_ld_seed': 1852064177, 'production_ld_seed': 1319559661, 'velocity_seed': 1030609449}, 'site_counts': [3, 3]}, {'run': 'SFKF_r1', 'run_id': 'runs_tetra6h/cg_SFKF_martini21_path_r1', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SFKF/r1', 'sequence': 'SFKF', 'replicate': 'r1', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SFKF_martini21_path_s1796133616', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SFKF_martini21_path_s1796133616', 'seeds': {'genion_seed': 2017532359, 'insert_seed': 1796133616, 'npt_ld_seed': 1232862996, 'nvt_ld_seed': 1910403857, 'production_ld_seed': 1719861977, 'velocity_seed': 532384163}, 'site_counts': [3, 3]}, {'run': 'SFKF_r2', 'run_id': 'runs_tetra6h/cg_SFKF_martini21_path_r2', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SFKF/r2', 'sequence': 'SFKF', 'replicate': 'r2', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SFKF_martini21_path_s35910761', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SFKF_martini21_path_s35910761', 'seeds': {'genion_seed': 1088800802, 'insert_seed': 35910761, 'npt_ld_seed': 1485798414, 'nvt_ld_seed': 1807190826, 'production_ld_seed': 1693786992, 'velocity_seed': 525061046}, 'site_counts': [3, 3]}, {'run': 'SFKF_r3', 'run_id': 'runs_tetra6h/cg_SFKF_martini21_path_r3', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SFKF/r3', 'sequence': 'SFKF', 'replicate': 'r3', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SFKF_martini21_path_s573453679', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SFKF_martini21_path_s573453679', 'seeds': {'genion_seed': 1228719910, 'insert_seed': 573453679, 'npt_ld_seed': 979542554, 'nvt_ld_seed': 8673715, 'production_ld_seed': 1490179276, 'velocity_seed': 1375011540}, 'site_counts': [3, 3]}, {'run': 'SFFK_r1', 'run_id': 'runs_tetra6h/cg_SFFK_martini21_path_r1', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SFFK/r1', 'sequence': 'SFFK', 'replicate': 'r1', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SFFK_martini21_path_s332482661', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SFFK_martini21_path_s332482661', 'seeds': {'genion_seed': 1877049985, 'insert_seed': 332482661, 'npt_ld_seed': 1952659117, 'nvt_ld_seed': 339845461, 'production_ld_seed': 846801377, 'velocity_seed': 2029357403}, 'site_counts': [3, 3]}, {'run': 'SFFK_r2', 'run_id': 'runs_tetra6h/cg_SFFK_martini21_path_r2', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SFFK/r2', 'sequence': 'SFFK', 'replicate': 'r2', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SFFK_martini21_path_s2146704476', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SFFK_martini21_path_s2146704476', 'seeds': {'genion_seed': 1223673862, 'insert_seed': 2146704476, 'npt_ld_seed': 275374848, 'nvt_ld_seed': 1455754944, 'production_ld_seed': 431603542, 'velocity_seed': 2000284433}, 'site_counts': [3, 3]}, {'run': 'SFFK_r3', 'run_id': 'runs_tetra6h/cg_SFFK_martini21_path_r3', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/SFFK/r3', 'sequence': 'SFFK', 'replicate': 'r3', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_SFFK_martini21_path_s953685973', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_SFFK_martini21_path_s953685973', 'seeds': {'genion_seed': 1574409516, 'insert_seed': 953685973, 'npt_ld_seed': 1479586685, 'nvt_ld_seed': 813316829, 'production_ld_seed': 2125511129, 'velocity_seed': 1998856629}, 'site_counts': [3, 3]}, {'run': 'KFFS_r1', 'run_id': 'runs_tetra6h/cg_KFFS_martini21_path_r1', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/KFFS/r1', 'sequence': 'KFFS', 'replicate': 'r1', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_KFFS_martini21_path_s858128250', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_KFFS_martini21_path_s858128250', 'seeds': {'genion_seed': 255729035, 'insert_seed': 858128250, 'npt_ld_seed': 795665434, 'nvt_ld_seed': 1510583388, 'production_ld_seed': 110163756, 'velocity_seed': 617832877}, 'site_counts': [3, 3]}, {'run': 'KFFS_r2', 'run_id': 'runs_tetra6h/cg_KFFS_martini21_path_r2', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/KFFS/r2', 'sequence': 'KFFS', 'replicate': 'r2', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_KFFS_martini21_path_s1171220010', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_KFFS_martini21_path_s1171220010', 'seeds': {'genion_seed': 386627016, 'insert_seed': 1171220010, 'npt_ld_seed': 1784154106, 'nvt_ld_seed': 339612293, 'production_ld_seed': 1951404614, 'velocity_seed': 688375774}, 'site_counts': [3, 3]}, {'run': 'KFFS_r3', 'run_id': 'runs_tetra6h/cg_KFFS_martini21_path_r3', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/KFFS/r3', 'sequence': 'KFFS', 'replicate': 'r3', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_KFFS_martini21_path_s1851999153', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_KFFS_martini21_path_s1851999153', 'seeds': {'genion_seed': 954524882, 'insert_seed': 1851999153, 'npt_ld_seed': 1570681467, 'nvt_ld_seed': 634174108, 'production_ld_seed': 2026682401, 'velocity_seed': 22649479}, 'site_counts': [3, 3]}, {'run': 'FKFS_r1', 'run_id': 'runs_tetra6h/cg_FKFS_martini21_path_r1', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/FKFS/r1', 'sequence': 'FKFS', 'replicate': 'r1', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_FKFS_martini21_path_s2090840103', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_FKFS_martini21_path_s2090840103', 'seeds': {'genion_seed': 1577806199, 'insert_seed': 2090840103, 'npt_ld_seed': 237449422, 'nvt_ld_seed': 169052946, 'production_ld_seed': 671206235, 'velocity_seed': 1130517002}, 'site_counts': [3, 3]}, {'run': 'FKFS_r2', 'run_id': 'runs_tetra6h/cg_FKFS_martini21_path_r2', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/FKFS/r2', 'sequence': 'FKFS', 'replicate': 'r2', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_FKFS_martini21_path_s7012988', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_FKFS_martini21_path_s7012988', 'seeds': {'genion_seed': 1796274253, 'insert_seed': 7012988, 'npt_ld_seed': 1690622801, 'nvt_ld_seed': 958261474, 'production_ld_seed': 1524296493, 'velocity_seed': 531220986}, 'site_counts': [3, 3]}, {'run': 'FKFS_r3', 'run_id': 'runs_tetra6h/cg_FKFS_martini21_path_r3', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/FKFS/r3', 'sequence': 'FKFS', 'replicate': 'r3', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_FKFS_martini21_path_s962499879', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_FKFS_martini21_path_s962499879', 'seeds': {'genion_seed': 1543319115, 'insert_seed': 962499879, 'npt_ld_seed': 2144104755, 'nvt_ld_seed': 1876081216, 'production_ld_seed': 2094042801, 'velocity_seed': 1400348093}, 'site_counts': [3, 3]}, {'run': 'FFKS_r1', 'run_id': 'runs_tetra6h/cg_FFKS_martini21_path_r1', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/FFKS/r1', 'sequence': 'FFKS', 'replicate': 'r1', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_FFKS_martini21_path_s621180478', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_FFKS_martini21_path_s621180478', 'seeds': {'genion_seed': 206099628, 'insert_seed': 621180478, 'npt_ld_seed': 1360505596, 'nvt_ld_seed': 1392439397, 'production_ld_seed': 1718178984, 'velocity_seed': 1852773359}, 'site_counts': [3, 3]}, {'run': 'FFKS_r2', 'run_id': 'runs_tetra6h/cg_FFKS_martini21_path_r2', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/FFKS/r2', 'sequence': 'FFKS', 'replicate': 'r2', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_FFKS_martini21_path_s764995475', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_FFKS_martini21_path_s764995475', 'seeds': {'genion_seed': 399099914, 'insert_seed': 764995475, 'npt_ld_seed': 805757566, 'nvt_ld_seed': 546831164, 'production_ld_seed': 1131864645, 'velocity_seed': 1986062522}, 'site_counts': [3, 3]}, {'run': 'FFKS_r3', 'run_id': 'runs_tetra6h/cg_FFKS_martini21_path_r3', 'analysis_run_id': 'future/tetrapeptide/tetra6h/M2_TETRA6H_HIGH_A/high/FFKS/r3', 'sequence': 'FFKS', 'replicate': 'r3', 'arm': 'M2_TETRA6H_HIGH_A', 'half': 'A', 'physical_dir': 'cg_FFKS_martini21_path_s247587827', 'dir': '<node>/second_paper_tetra6h_m2_runs_high_v0_1/M2_TETRA6H_HIGH_A/cg_FFKS_martini21_path_s247587827', 'seeds': {'genion_seed': 440919085, 'insert_seed': 247587827, 'npt_ld_seed': 1013108106, 'nvt_ld_seed': 1387976919, 'production_ld_seed': 1462986123, 'velocity_seed': 1062488928}, 'site_counts': [3, 3]}]
DECLARATION_SHA='42b7a5d92e6962692f203248b7b43bc25a69e2ffadcd0b9a1214c81cd660532e'
SCAN_SOURCE='"""Strict physical XTC time-grid evidence shared by M3 smoke and production.\n\nThe public producer is path-only.  It runs exactly ``gmx check -f <xtc>`` and\nindependently scans every XTC/XDR frame header from the bound physical file.\nGROMACS progress output is deliberately treated as a sparse progress display,\nnot as a complete frame list.  Complete-grid authority comes from the XTC\nheaders, while the fixed ``gmx check`` transcript must independently report the\nsame frame count, cadence, atom count, first frame, and last frame.\n\nNo trajectory coordinates are decoded, no third-party package is imported, and\nthis module never opens an output file.\n"""\nfrom __future__ import annotations\n\nimport hashlib\nimport io\nimport json\nimport math\nimport os\nimport re\nimport stat\nimport struct\nimport subprocess\n\n\nEVIDENCE_SCHEMA = "adapted-m3-physical-xtc-grid-evidence-v0.1"\nSCAN_SCHEMA = "adapted-m3-streaming-xtc-xdr-header-scan-v0.1"\nCHECK_SCHEMA = "adapted-m3-gmx-check-structured-transcript-v0.1"\nXTC_MAGIC = 1995\n_SHA_RE = re.compile(r"^[0-9a-f]{64}$")\n_NUMBER = r"[-+]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[Ee][-+]?\\d+)?"\n_READING_RE = re.compile(\n    r"Reading\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_LAST_RE = re.compile(r"Last\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_ATOM_RE = re.compile(r"(?m)^\\s*#\\s*Atoms\\s+(\\d+)\\s*$")\n_SUMMARY_RE = re.compile(\n    r"(?m)^\\s*(Step|Time|Coords|Box)\\s+(\\d+)\\s+(%s)\\s*$" % _NUMBER)\n\n\nclass XtcPhysicalGridError(Exception):\n    """Fail-closed refusal in physical XTC grid validation."""\n\n\ndef _require(condition, reason):\n    if not condition:\n        raise XtcPhysicalGridError(reason)\n\n\ndef _sha(raw):\n    return hashlib.sha256(bytes(raw)).hexdigest()\n\n\ndef _canonical(value):\n    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,\n                      allow_nan=False).encode("utf-8")\n\n\ndef _is_sha(value):\n    return isinstance(value, str) and _SHA_RE.fullmatch(value) is not None\n\n\ndef _exact_int(value, where, *, positive=False):\n    _require(type(value) is int, "%s_not_int" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return value\n\n\ndef _finite_number(value, where, *, positive=False):\n    _require(type(value) in (int, float) and math.isfinite(value), "%s_not_finite" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return float(value)\n\n\nclass _HashedReader:\n    def __init__(self, stream, size):\n        self.stream = stream\n        self.size = size\n        self.offset = 0\n        self.hasher = hashlib.sha256()\n\n    def read_exact(self, count, where):\n        _require(type(count) is int and count >= 0, "xtc_read_count_invalid:%s" % where)\n        _require(self.offset + count <= self.size, "xtc_payload_past_eof:%s" % where)\n        chunks, remaining = [], count\n        while remaining:\n            chunk = self.stream.read(min(remaining, 1024 * 1024))\n            _require(isinstance(chunk, (bytes, bytearray)) and chunk,\n                     "xtc_short_read:%s" % where)\n            chunks.append(bytes(chunk))\n            self.hasher.update(chunk)\n            self.offset += len(chunk)\n            remaining -= len(chunk)\n        return b"".join(chunks)\n\n    def read_magic_or_eof(self):\n        if self.offset == self.size:\n            return None\n        return self.read_exact(4, "magic")\n\n\ndef _scan_stream(stream, size, *, expected_size, expected_sha256, expected_frames,\n                 expected_step_delta, expected_time_delta_ps):\n    """Private pure core used by both path validation and deterministic tests."""\n    _exact_int(size, "xtc_size")\n    _exact_int(expected_size, "expected_xtc_size", positive=True)\n    _require(size == expected_size, "xtc_size_ne_expected")\n    _require(_is_sha(expected_sha256), "expected_xtc_sha256_invalid")\n    _exact_int(expected_frames, "expected_frames", positive=True)\n    _exact_int(expected_step_delta, "expected_step_delta", positive=True)\n    cadence = _finite_number(expected_time_delta_ps, "expected_time_delta_ps", positive=True)\n\n    reader = _HashedReader(stream, size)\n    frame_index = 0\n    natoms_fixed = None\n    first_step = first_time = last_step = last_time = None\n    grid_hasher = hashlib.sha256()\n    while True:\n        magic_raw = reader.read_magic_or_eof()\n        if magic_raw is None:\n            break\n        magic = struct.unpack(">i", magic_raw)[0]\n        _require(magic == XTC_MAGIC, "xtc_magic_ne_1995:%d" % frame_index)\n        natoms = struct.unpack(">i", reader.read_exact(4, "natoms"))[0]\n        step = struct.unpack(">i", reader.read_exact(4, "step"))[0]\n        time_ps = struct.unpack(">f", reader.read_exact(4, "time"))[0]\n        box = struct.unpack(">9f", reader.read_exact(36, "box"))\n        _require(natoms > 0, "xtc_natoms_not_positive:%d" % frame_index)\n        if natoms_fixed is None:\n            natoms_fixed = natoms\n        _require(natoms == natoms_fixed, "xtc_natoms_drift:%d" % frame_index)\n        _require(math.isfinite(time_ps), "xtc_time_not_finite:%d" % frame_index)\n        _require(all(math.isfinite(value) for value in box),\n                 "xtc_box_not_finite:%d" % frame_index)\n        expected_step = frame_index * expected_step_delta\n        expected_time = frame_index * cadence\n        _require(step == expected_step, "xtc_step_grid_ne_expected:%d:%d/%d" %\n                 (frame_index, step, expected_step))\n        _require(time_ps == expected_time, "xtc_time_grid_ne_expected:%d:%.9g/%.9g" %\n                 (frame_index, time_ps, expected_time))\n\n        coordinate_count = struct.unpack(">i", reader.read_exact(4, "coordinate_count"))[0]\n        _require(coordinate_count == natoms,\n                 "xtc_coordinate_count_ne_natoms:%d" % frame_index)\n        if coordinate_count <= 9:\n            coords = struct.unpack(">%df" % (3 * coordinate_count),\n                                   reader.read_exact(12 * coordinate_count, "coordinates"))\n            _require(all(math.isfinite(value) for value in coords),\n                     "xtc_coordinate_not_finite:%d" % frame_index)\n        else:\n            precision = struct.unpack(">f", reader.read_exact(4, "precision"))[0]\n            _require(math.isfinite(precision) and precision > 0,\n                     "xtc_precision_not_finite_positive:%d" % frame_index)\n            reader.read_exact(24, "minmax_ints")\n            smallidx = struct.unpack(">i", reader.read_exact(4, "smallidx"))[0]\n            _require(smallidx >= 0, "xtc_smallidx_negative:%d" % frame_index)\n            compressed_size = struct.unpack(">i", reader.read_exact(4, "compressed_size"))[0]\n            _require(compressed_size > 0, "xtc_compressed_size_not_positive:%d" % frame_index)\n            padded = (compressed_size + 3) & ~3\n            reader.read_exact(padded, "compressed_payload")\n\n        if frame_index == 0:\n            first_step, first_time = step, time_ps\n        last_step, last_time = step, time_ps\n        grid_hasher.update(struct.pack(">qii f", frame_index, natoms, step, time_ps))\n        frame_index += 1\n\n    _require(reader.offset == size, "xtc_scan_end_offset_ne_file_size")\n    _require(frame_index == expected_frames,\n             "xtc_frame_count_ne_expected:%d/%d" % (frame_index, expected_frames))\n    observed_sha = reader.hasher.hexdigest()\n    _require(observed_sha == expected_sha256, "xtc_sha256_ne_expected")\n    return {"schema": SCAN_SCHEMA, "file_size": size, "file_sha256": observed_sha,\n            "frames": frame_index, "natoms": natoms_fixed,\n            "first_step": first_step, "last_step": last_step,\n            "first_time_ps": first_time, "last_time_ps": last_time,\n            "step_delta": expected_step_delta, "time_delta_ps": cadence,\n            "end_offset": reader.offset, "header_grid_digest": grid_hasher.hexdigest()}\n\n\ndef _scan_bytes(raw, **expected):\n    _require(isinstance(raw, (bytes, bytearray)), "xtc_bytes_not_bytes")\n    return _scan_stream(io.BytesIO(bytes(raw)), len(raw), **expected)\n\n\ndef _parse_check_text(text, scan, *, expected_frames, expected_time_delta_ps):\n    _require(isinstance(text, str) and text, "gmx_check_text_empty")\n    normalized = text.replace("\\r", "\\n")\n    readings = [(int(index), float(time_ps)) for index, time_ps in _READING_RE.findall(normalized)]\n    _require(readings, "gmx_check_reading_rows_empty")\n    _require(readings[0] == (0, 0.0), "gmx_check_first_reading_ne_zero")\n    _require(all(b[0] > a[0] for a, b in zip(readings, readings[1:])),\n             "gmx_check_reading_frames_not_strict_increasing")\n    cadence = float(expected_time_delta_ps)\n    for index, time_ps in readings:\n        _require(index < expected_frames and time_ps == index * cadence,\n                 "gmx_check_progress_row_ne_grid:%d" % index)\n    _require(readings[-1] == (expected_frames - 1, (expected_frames - 1) * cadence),\n             "gmx_check_last_reading_ne_expected")\n\n    last_rows = [(int(index), float(time_ps)) for index, time_ps in _LAST_RE.findall(normalized)]\n    _require(len(last_rows) == 1, "gmx_check_last_frame_ne_exactly_one")\n    _require(last_rows[0] == readings[-1], "gmx_check_last_frame_ne_last_reading")\n    atom_rows = [int(value) for value in _ATOM_RE.findall(normalized)]\n    _require(atom_rows == [scan["natoms"]], "gmx_check_atom_count_ne_scan")\n\n    summary = {}\n    for role, frames, timestep in _SUMMARY_RE.findall(normalized):\n        _require(role not in summary, "gmx_check_summary_duplicate:%s" % role)\n        summary[role] = {"frames": int(frames), "timestep_ps": float(timestep)}\n    _require(set(summary) == {"Step", "Time", "Coords", "Box"},\n             "gmx_check_summary_roles_ne_exact")\n    for role, row in summary.items():\n        _require(row == {"frames": expected_frames, "timestep_ps": cadence},\n                 "gmx_check_summary_ne_expected:%s" % role)\n    return {"progress_rows": len(readings),\n            "first_progress": {"frame": readings[0][0], "time_ps": readings[0][1]},\n            "last_progress": {"frame": readings[-1][0], "time_ps": readings[-1][1]},\n            "last_frame": {"frame": last_rows[0][0], "time_ps": last_rows[0][1]},\n            "summary": summary}\n\n\ndef _validate_check_capture(capture, scan, *, expected_argv, expected_frames,\n                            expected_time_delta_ps):\n    _require(isinstance(capture, dict), "gmx_check_capture_not_map")\n    argv = capture.get("argv")\n    _require(argv == list(expected_argv), "gmx_check_argv_ne_expected")\n    _require(type(capture.get("rc")) is int and capture["rc"] == 0, "gmx_check_rc_ne_zero")\n    stdout = capture.get("raw_stdout_text", capture.get("stdout_text"))\n    stderr = capture.get("raw_stderr_text", "")\n    _require(isinstance(stdout, str) and isinstance(stderr, str), "gmx_check_raw_text_not_str")\n    if "raw_stdout_sha256" in capture:\n        _require(capture["raw_stdout_sha256"] == _sha(stdout.encode("utf-8")),\n                 "gmx_check_stdout_sha_ne")\n    if "raw_stderr_sha256" in capture:\n        _require(capture["raw_stderr_sha256"] == _sha(stderr.encode("utf-8")),\n                 "gmx_check_stderr_sha_ne")\n    parsed = _parse_check_text(stdout + "\\n" + stderr, scan,\n                               expected_frames=expected_frames,\n                               expected_time_delta_ps=expected_time_delta_ps)\n    return {"schema": CHECK_SCHEMA, "argv": list(argv), "rc": 0,\n            "raw_stdout_text": stdout, "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n            "raw_stderr_text": stderr, "raw_stderr_sha256": _sha(stderr.encode("utf-8")),\n            **parsed}\n\n\ndef _verify_bytes_and_capture(raw, capture, *, expected_relpath, expected_size,\n                              expected_sha256, expected_frames, expected_step_delta,\n                              expected_time_delta_ps, expected_argv):\n    scan = _scan_bytes(raw, expected_size=expected_size, expected_sha256=expected_sha256,\n                       expected_frames=expected_frames,\n                       expected_step_delta=expected_step_delta,\n                       expected_time_delta_ps=expected_time_delta_ps)\n    check = _validate_check_capture(capture, scan, expected_argv=expected_argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": expected_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames,\n                             "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef _canonical_absolute_file(path, where):\n    _require(isinstance(path, str) and path.startswith("/"), "%s_not_absolute" % where)\n    _require(path == os.path.realpath(path), "%s_not_canonical" % where)\n    try:\n        info = os.lstat(path)\n    except OSError as exc:\n        raise XtcPhysicalGridError("%s_missing:%s" % (where, exc)) from exc\n    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),\n             "%s_not_regular_nonsymlink" % where)\n    return info\n\n\ndef _scan_path(path, **expected):\n    info = _canonical_absolute_file(path, "xtc_path")\n    with open(path, "rb", buffering=1024 * 1024) as stream:\n        return _scan_stream(stream, info.st_size, **expected)\n\n\ndef capture_and_verify_xtc_grid(*, xtc_path, gmx_realpath, cwd, xtc_relpath, evidence_env,\n                                expected_size, expected_sha256, expected_frames,\n                                expected_step_delta, expected_time_delta_ps):\n    """Produce physical grid evidence using only bound paths and a fixed read-only command.\n\n    There is intentionally no runner, transcript, stdout, or times-text parameter.\n    """\n    _canonical_absolute_file(xtc_path, "xtc_path")\n    _canonical_absolute_file(gmx_realpath, "gmx_realpath")\n    _require(os.access(gmx_realpath, os.X_OK), "gmx_realpath_not_executable")\n    _require(isinstance(cwd, str) and cwd.startswith("/") and cwd == os.path.realpath(cwd)\n             and os.path.isdir(cwd) and not os.path.islink(cwd), "xtc_cwd_not_canonical_directory")\n    _require(isinstance(xtc_relpath, str) and xtc_relpath and not xtc_relpath.startswith("/")\n             and ".." not in xtc_relpath.split("/") and "\\\\" not in xtc_relpath,\n             "xtc_relpath_invalid")\n    _require(os.path.join(cwd, xtc_relpath) == xtc_path, "xtc_path_ne_cwd_relpath")\n    _require(isinstance(evidence_env, dict) and evidence_env\n             and all(isinstance(k, str) and k and isinstance(v, str)\n                     for k, v in evidence_env.items()), "evidence_env_invalid")\n    _require(evidence_env.get("GMX_MAXBACKUP") == "-1", "evidence_env_gmx_maxbackup_ne_minus_one")\n    argv = [gmx_realpath, "check", "-f", xtc_relpath]\n    try:\n        proc = subprocess.run(argv, cwd=cwd, env=dict(evidence_env), stdin=subprocess.DEVNULL,\n                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)\n    except OSError as exc:\n        raise XtcPhysicalGridError("gmx_check_launch_failed:%s" % exc) from exc\n    try:\n        stdout, stderr = proc.stdout.decode("utf-8"), proc.stderr.decode("utf-8")\n    except UnicodeDecodeError as exc:\n        raise XtcPhysicalGridError("gmx_check_output_not_utf8") from exc\n    scan = _scan_path(xtc_path, expected_size=expected_size, expected_sha256=expected_sha256,\n                      expected_frames=expected_frames, expected_step_delta=expected_step_delta,\n                      expected_time_delta_ps=expected_time_delta_ps)\n    capture = {"argv": argv, "rc": proc.returncode,\n               "raw_stdout_text": stdout, "raw_stderr_text": stderr,\n               "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n               "raw_stderr_sha256": _sha(stderr.encode("utf-8"))}\n    check = _validate_check_capture(capture, scan, expected_argv=argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": xtc_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames, "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef validate_persisted_xtc_grid(*, xtc_path, evidence_path):\n    """Read an evidence file by path, then rehash and rescan its physical XTC."""\n    _canonical_absolute_file(evidence_path, "xtc_evidence_path")\n    with open(evidence_path, "rb") as stream:\n        raw_evidence = stream.read()\n    try:\n        evidence = json.loads(raw_evidence.decode("utf-8"))\n    except (UnicodeDecodeError, json.JSONDecodeError) as exc:\n        raise XtcPhysicalGridError("xtc_evidence_not_utf8_json") from exc\n    _require(_canonical(evidence) + b"\\n" == raw_evidence,\n             "xtc_evidence_not_canonical_plus_lf")\n    _require(isinstance(evidence, dict) and evidence.get("schema") == EVIDENCE_SCHEMA,\n             "xtc_evidence_schema_ne")\n    claimed = evidence.get("evidence_digest")\n    unsigned = {k: v for k, v in evidence.items() if k != "evidence_digest"}\n    _require(_is_sha(claimed) and claimed == _sha(_canonical(unsigned)), "xtc_evidence_digest_ne")\n    artifact, expected = evidence.get("artifact"), evidence.get("expected")\n    _require(isinstance(artifact, dict) and set(artifact) == {"relpath", "size", "sha256"},\n             "xtc_evidence_artifact_keys_ne")\n    _require(isinstance(expected, dict)\n             and set(expected) == {"frames", "step_delta", "time_delta_ps"},\n             "xtc_evidence_expected_keys_ne")\n    scan = _scan_path(xtc_path, expected_size=artifact["size"],\n                      expected_sha256=artifact["sha256"], expected_frames=expected["frames"],\n                      expected_step_delta=expected["step_delta"],\n                      expected_time_delta_ps=expected["time_delta_ps"])\n    _require(scan == evidence.get("scan"), "xtc_evidence_scan_ne_physical")\n    check = _validate_check_capture(evidence.get("gmx_check"), scan,\n                                    expected_argv=evidence["gmx_check"].get("argv", []),\n                                    expected_frames=expected["frames"],\n                                    expected_time_delta_ps=expected["time_delta_ps"])\n    _require(check == evidence.get("gmx_check"), "xtc_evidence_check_ne_validated")\n    return evidence\n\n\n__all__ = ["EVIDENCE_SCHEMA", "XtcPhysicalGridError", "capture_and_verify_xtc_grid",\n           "validate_persisted_xtc_grid"]\n'
SCANNER_SHA='521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3'
KERNEL_SHA='c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416'
DEFINITIONS_DECLARATION_SHA='745b124e2ccfe6b23aae9563acb51a42c95051aace55ea69751f794433ab1b31'
CANDIDATE_SHA='__FILLED_AT_EXECUTE__'
DEFINITIONS={'kind': 'Existing authorized tetra6h high xb2 source-locator only', 'contact': 'cross-peptide aromatic side-chain site MIC distance <= 0.600 nm; dedup residue pair then peptide pair (same kernel as the low read)', 'sites': 'declaration 2026-09-10 §2 table: PHE SC1-SC3 in both models; TRP M2 SC1-SC4, adapted-M3 SC1-SC5 (SC3 = zero-mass virtual site, kept in contact and geometry); two aromatic residues per peptide: SKFFS F3,F4 / SFKFS F2,F4 / SFFKS F2,F3 (3,3); SKWWS W3,W4 / SWKWS W2,W4 / SWWKS W2,W3 (M2 (4,4) / M3 (5,5)); SWDFS W2,F4 / SWFDS W2,F3 (M2 (4,3) / M3 (5,3)); slot 0 = the N-terminal aromatic residue; order peptide -> residue -> site; checked per run against the receipt-bound ITP', 'frames': 'every grid frame enters the site readout whatever its D/F/P state; no frame skipped', 'O': "per peptide |intersection|/|union| of the two aromatic residues' partner-peptide sets; empty union missing (never 0)", 'coverage': 'O_coverage_fraction (frame mean) and O_frames_with_coverage per window and block', 'd': 'MIC distance between the equal-weight site centres of the two aromatic residues, every peptide (G6: W centre to F centre, different site counts); guards as the kernel; endpoint = mean', 'windows': {'main_ps': [500, 299500], 'late_ps': [300500, 599500], 'stride_ps': 1000, 'frames_per_window': 300, 'block_frames': 50, 'blocks_per_window': 6, 'qc_frame_ps': 600000}, 'aggregation': 'equal frame weight; run endpoint = whole-window valid-frame mean; blocks never reweight it; batch = three runs equally weighted', 'concentration': "per frame N_actual*1000/(0.602214076*V_frame) mM with N_actual counted in the receipt-bound GRO (= 1200); window value = frame mean c. Derived by the judge only (pre-read note §3): aromatic residues 2c, residues 5c, beads 15c/17c/15c (M2 G1/G4/G6) or 15c/19c/16c (M3), mass c*M/1000 g/L with M from the production TPR check receipts, NA / CL counts from the receipt's packing.molecule_counts (local copy, sha256 = source_identity.receipt.sha256), expected NA - CL = -1200 q", 'independence': 'independent runs are the replicate unit; frames, blocks and the two windows of one run are not', 'reading': 'Original frozen contract; unchanged functions, endpoint coverage, original range rules; no MD'}

import os, sys, datetime, time, struct, socket
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import scipy, MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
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

def aggregate(frame_rows):
    keys = ("residue_contact_degree_all_peptides", "aromatic_partner_degree_all_peptides", "O_coverage_fraction",
            "O_mean_covered_peptides", "no_aromatic_partner_fraction", "distance_mean_nm", "distance_median_nm")
    out = {"n_frames": len(frame_rows)}
    for key in keys:
        values = [row[key] for row in frame_rows if row[key] is not None]
        out[key] = float(np.mean(values)) if values else None
    out["O_frames_with_coverage"] = sum(row["O_mean_covered_peptides"] is not None for row in frame_rows)
    return out
def scanner_namespace(scan_source, wanted):
    """Execute unchanged frozen scanner in private memory; capture frame offsets."""
    ns = {"__name__": "_second_paper_readonly_scan"}
    exec(compile(scan_source, "<frozen_xtc_grid_source>", "exec"), ns)
    base = ns["_HashedReader"]
    captured = []

    class CapturingReader(base):
        def __init__(self, stream, size):
            super().__init__(stream, size)
            self.frame_index = -1
            self.active = False
            self.frame_start = 0
            self.frame_hash = None
            self.prefix = bytearray()

        def finish_selected(self):
            if self.active:
                import struct
                head = bytes(self.prefix)
                natoms = struct.unpack(">i", head[4:8])[0]
                captured.append({
                    "frame_index": self.frame_index, "byte_offset": self.frame_start,
                    "byte_length": self.offset - self.frame_start,
                    "raw_frame_sha256": self.frame_hash.hexdigest(),
                    "natoms": natoms, "step": struct.unpack(">i", head[8:12])[0],
                    "time_ps": struct.unpack(">f", head[12:16])[0],
                    "box": list(struct.unpack(">9f", head[16:52])),
                    "precision": struct.unpack(">f", head[56:60])[0] if natoms > 9 else None,
                })
                self.active = False

        def read_magic_or_eof(self):
            self.finish_selected()
            if self.offset == self.size:
                return None
            self.frame_index += 1
            self.frame_start = self.offset
            self.active = self.frame_index in wanted
            self.frame_hash = hashlib.sha256() if self.active else None
            self.prefix = bytearray()
            return super().read_magic_or_eof()

        def read_exact(self, count, where):
            raw = super().read_exact(count, where)
            if self.active:
                self.frame_hash.update(raw)
                self.prefix.extend(raw[:max(0, 92 - len(self.prefix))])
            return raw

    ns["_HashedReader"] = CapturingReader
    return ns, captured

started=time.monotonic()
def emit(v): print(json.dumps(v,ensure_ascii=False,allow_nan=False,separators=(",",":")),flush=True)
def is_sha256(v): return isinstance(v,str) and len(v)==64 and all(c in "0123456789abcdef" for c in v)
def read_small(path, limit=20000000):
    path=Path(path); st=path.lstat()
    require(path.is_file() and not path.is_symlink() and st.st_size<limit, "small_source_unreadable:"+str(path))
    raw=path.read_bytes(); return raw, {"path":str(path),"size":len(raw),"sha256":hashlib.sha256(raw).hexdigest()}
def read_receipt(path):
    # the only unbound read: the receipt is self-checked by receipt_digest and must bind every other source by sha256
    require(Path(path).name=="run_receipt.json", "unbound_read_not_receipt:"+str(path)); return read_small(path)
def read_bound(path, expected_sha, limit=20000000):
    require(is_sha256(expected_sha), "expected_sha_not_64hex:"+str(path))
    raw,ident=read_small(path,limit); require(ident["sha256"]==expected_sha, "source_sha_ne:"+str(path)); return raw,ident
def stable(st): return (st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns)
def canonical(v): return json.dumps(v,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def receipt_digest(v): return hashlib.sha256(json.dumps(v,sort_keys=True,ensure_ascii=False,separators=(",",":"),allow_nan=False).encode("utf-8")).hexdigest()
def boot_id():
    p=Path("/proc/sys/kernel/random/boot_id"); return p.read_text().strip() if p.exists() else None
def concentration_mM(n, lengths): return float(n*1000/(0.602214076*np.prod(lengths)))
def check_receipt(rc, b):
    require(rc.get("schema")==RECEIPT_SCHEMA and rc.get("status")=="B3_RUN_TECHNICAL_PASS", "receipt_status_ne")
    require(rc.get("receipt_digest")==receipt_digest({k:v for k,v in rc.items() if k!="receipt_digest"}), "receipt_digest_ne")
    require(rc["arm"]==b["arm"] and rc["pipeline"]==MODEL and rc["sequence"]==b["sequence"], "receipt_identity_ne")
    require(rc["replicate"]==b["replicate"], "receipt_replicate_ne")
    require(rc["run_id"]==b["run_id"] and rc["physical_dir"]==b["physical_dir"], "receipt_run_ne")
    require({k:rc["seeds"][k] for k in b["seeds"]}==b["seeds"] and rc["program"]["seed_manifest_digest"]==SEED_MANIFEST_DIGEST, "receipt_seeds_ne")
    require(rc["packing"]["n_molecules_actual"]==N, "receipt_n_ne")
    t=rc["trajectory"]; require(t["frames"]==30001 and t["dt_ps"]==20.0 and t["last_ps"]==600000.0, "receipt_trajectory_ne")
    for name,v in (("peptide_itp",rc["packing"].get("peptide_itp_sha256")),("md_tpr",t.get("md_tpr_sha256")),("md_gro",t.get("md_gro_sha256"))):
        require(is_sha256(v), "receipt_sha_not_64hex:"+name)   # a null/empty receipt sha must never disable the source binding
    x=t["md_xtc"]
    require(isinstance(x["path"],str) and os.path.normpath(x["path"])==b["dir"]+"/md.xtc" and type(x["size"]) is int and x["size"]>0
            and is_sha256(x["sha256"]), "receipt_xtc_ne")
    return {"path":b["dir"]+"/md.xtc","size":x["size"],"sha256":x["sha256"]}
def parse_itp_atoms(text):
    section,rows,mols=None,[],0
    for line in text.split("\n"):
        content=line.split(";",1)[0].strip()
        if not content: continue
        if content.startswith("[") and content.endswith("]"):
            section=content[1:-1].strip().lower(); mols+=section=="moleculetype"; continue
        if section=="atoms":
            require(not content.startswith("#"), "itp_directive_in_atoms")
            t=content.split(); require(len(t) in (7,8) and t[0]==str(len(rows)+1), "itp_atom_row_ne:%d"%(len(rows)+1))
            rows.append({"residue_index":int(t[2]),"residue_name":t[3],"bead_name":t[4],"mass":float(t[7]) if len(t)==8 else None})
    require(mols==1 and len(rows)>0, "itp_moleculetype_or_atoms_ne")
    return rows
def aromatic_selection(seq, template):
    order=[]
    for t in template:
        if not order or order[-1]!=t["residue_index"]: order.append(t["residue_index"])
    require(len(order)==3 and len(set(order))==3, "itp_residue_count_ne_3")
    require([{t["residue_name"] for t in template if t["residue_index"]==r} for r in order]==[{AA3[a]} for a in seq], "itp_residue_names_ne_sequence")
    arom=[(r,AA3[a]) for r,a in zip(order,seq) if a in "FYW"]; require(len(arom)==2, "two_aromatic_residues_required")
    local,counts,residues=[],[],[]
    for r,res in arom:
        table=SITE_TABLE[res]; side=[t["bead_name"] for t in template if t["residue_index"]==r and t["bead_name"]!="BB"]
        require(sorted(side)==sorted(table) and len(side)==len(set(side)), "site_table_ne_itp:"+res)
        for name in table:
            hit=[i for i,t in enumerate(template) if t["residue_index"]==r and t["bead_name"]==name]
            require(len(hit)==1, "site_not_unique:"+res+name); local.append(hit[0])
        counts.append(len(table)); residues.append({"residue_index":r,"residue_name":res,"sites":table,"itp_mass":[template[i]["mass"] for i in local[-len(table):]]})
    return local, counts, residues
def parse_gro_prefix(gro_bytes, n_solute, expect):
    lines=gro_bytes.decode("ascii").splitlines(); natoms=int(lines[1]); require(len(lines)==natoms+3, "gro_line_count_ne")
    require(natoms>n_solute, "gro_natoms_le_solute")
    xyz=np.empty((n_solute,3),dtype=float)
    for i,line in enumerate(lines[2:2+n_solute]):
        res,bead=expect(i); require(line[5:10].strip()==res and line[10:15].strip()==bead, "gro_prefix_label_ne:%d"%i)
        xyz[i]=[float(line[20:28]),float(line[28:36]),float(line[36:44])]
    return natoms, xyz
def gro_peptide_atoms(gro_bytes):
    # actual N: atoms with an amino-acid residue name anywhere in the sha-bound GRO (a 601st copy or a stray peptide atom after
    # the solvent is counted too), not only the declared prefix; solvent/ion names (W, ION, NA+, CL-, NA, CL) are not amino acids
    lines=gro_bytes.decode("ascii").splitlines(); natoms=int(lines[1]); names=set(AA3.values())
    require(len(lines)==natoms+3, "gro_line_count_ne")
    return sum(1 for line in lines[2:2+natoms] if line[5:10].strip() in names)
def check_xtc_header(path, st, natoms):
    # cheap binding-time guard, first 56 bytes only (frame 0: magic, natoms, step, time, box, coordinate count): a wrong file or an
    # atom-count mismatch stops the node before any decode. The whole-file sha256 stays at decode time (frozen scanner).
    with open(path,"rb") as fh:
        require(stable(os.fstat(fh.fileno()))==stable(st), "xtc_open_identity_ne_lstat")
        head=fh.read(56)
    require(len(head)==56, "xtc_header_short:%d"%len(head))
    magic,n0,step,t0=struct.unpack(">iiif",head[:16]); n1=struct.unpack(">i",head[52:56])[0]
    require(magic==1995, "xtc_header_magic_ne_1995:%d"%magic)
    require(n0==natoms and n1==natoms, "xtc_header_natoms_ne_gro:%d:%d:%d"%(n0,n1,natoms))
    require(step==0 and t0==0.0, "xtc_header_frame0_not_step0_t0:%d:%r"%(step,t0))   # the scanner grid requires frame 0 at 0/0
def bind_run(b):
    run=Path(b["dir"])
    raw,rid=read_receipt(run/"run_receipt.json"); rc=json.loads(raw); xtc=check_receipt(rc,b)
    itp,iid=read_bound(run/ITP_NAME,rc["packing"]["peptide_itp_sha256"])
    _,tid=read_bound(run/"md.tpr",rc["trajectory"]["md_tpr_sha256"])
    gro,gid=read_bound(run/"md.gro",rc["trajectory"]["md_gro_sha256"])
    template=parse_itp_atoms(itp.decode("utf-8")); bpp=len(template)
    local,counts,residues=aromatic_selection(b["sequence"],template)
    require(counts==b["site_counts"], "site_counts_ne_declared_table")
    natoms,gro_xyz=parse_gro_prefix(gro,bpp*N,lambda i:(template[i%bpp]["residue_name"],template[i%bpp]["bead_name"]))
    n_pep=gro_peptide_atoms(gro); require(n_pep==bpp*N, "gro_peptide_atoms_ne_N_copies:%d:%d"%(n_pep,bpp*N))
    n_actual=n_pep//bpp   # counted from the data; equals the receipt's n_molecules_actual and the nominal N (both required)
    p=Path(xtc["path"]); st=p.lstat(); require(p.is_file() and not p.is_symlink() and st.st_size==xtc["size"], "xtc_stat_ne_receipt")
    check_xtc_header(p,st,natoms)
    select=np.array([bpp*m+i for m in range(n_actual) for i in local],dtype=int)
    ident={"receipt":{**rid,"receipt_digest":rc["receipt_digest"]},"itp":iid,"tpr":tid,"gro":gid,"xtc":xtc}
    info={"n_molecules":n_actual,"n_molecules_actual_gro":n_actual,"n_molecules_actual_receipt":rc["packing"]["n_molecules_actual"],
          "n_molecules_nominal":N,"beads_per_peptide":bpp,"n_solute":bpp*n_actual,"natoms":natoms,"site_counts":counts,"aromatic_residues":residues}
    return ident, info, select, gro_xyz

# penta3 override (pre-read note §8): residue-count guard = sequence length; every other line identical
def aromatic_selection(seq, template):
    order=[]
    for t in template:
        if not order or order[-1]!=t["residue_index"]: order.append(t["residue_index"])
    require(len(order)==len(seq) and len(set(order))==len(seq), "itp_residue_count_ne_sequence_length")
    require([{t["residue_name"] for t in template if t["residue_index"]==r} for r in order]==[{AA3[a]} for a in seq], "itp_residue_names_ne_sequence")
    arom=[(r,AA3[a]) for r,a in zip(order,seq) if a in "FYW"]; require(len(arom)==2, "two_aromatic_residues_required")
    local,counts,residues=[],[],[]
    for r,res in arom:
        table=SITE_TABLE[res]; side=[t["bead_name"] for t in template if t["residue_index"]==r and t["bead_name"]!="BB"]
        require(sorted(side)==sorted(table) and len(side)==len(set(side)), "site_table_ne_itp:"+res)
        for name in table:
            hit=[i for i,t in enumerate(template) if t["residue_index"]==r and t["bead_name"]==name]
            require(len(hit)==1, "site_not_unique:"+res+name); local.append(hit[0])
        counts.append(len(table)); residues.append({"residue_index":r,"residue_name":res,"sites":table,"itp_mass":[template[i]["mass"] for i in local[-len(table):]]})
    return local, counts, residues

def summarize(rows):
    out=aggregate(rows); out["concentration_frame_mean_mM"]=float(np.mean([r["concentration_mM"] for r in rows])); return out
def decode_and_compute(xtc_path, expected, natoms_expected, select, site_counts, gro_xyz, n_solute, n_molecules=None):
    # n_molecules: the actual N counted in the sha-bound GRO at binding (default: the count implied by the site selection)
    n_mol=len(select)//sum(site_counts) if n_molecules is None else int(n_molecules)
    require(n_mol==N and len(select)==n_mol*sum(site_counts), "n_molecules_ne_selection_or_nominal:%d"%n_mol)
    xtc=Path(xtc_path); before=xtc.stat()
    require(not xtc.is_symlink() and before.st_size==expected["size"], "xtc_size_ne_or_symlink")
    wanted=set(range(25,30000,50))|{30000}
    ns,frames=scanner_namespace(SCAN_SOURCE,wanted)
    with xtc.open("rb",buffering=8<<20) as handle:
        require(stable(os.fstat(handle.fileno()))==stable(before),"xtc_open_identity_ne")
        scan=ns["_scan_stream"](handle,before.st_size,expected_size=expected["size"],expected_sha256=expected["sha256"],
                                expected_frames=30001,expected_step_delta=1000,expected_time_delta_ps=20.0)
        require(stable(os.fstat(handle.fileno()))==stable(before),"xtc_changed_in_hash")
    require(scan["natoms"]==natoms_expected and len(frames)==601 and [f["frame_index"] for f in frames]==list(range(25,30000,50))+[30000], "scan_or_selection_ne")
    rows=[]; row_hash=hashlib.sha256(); header_hash=hashlib.sha256(); qc=None
    require(stable(xtc.stat())==stable(before),"xtc_changed_before_decode")
    with XTCFile(str(xtc),"r") as xdr:
      for frame in frames:
        xdr._bytes_seek(frame["byte_offset"]); data=xdr.read()
        require(data.step==frame["step"] and data.time==frame["time_ps"] and data.x.shape==(natoms_expected,3) and np.isfinite(data.x).all(), "decoded_frame_identity_ne")
        box=np.asarray(data.box,dtype=float); require(np.array_equal(box,np.array(frame["box"]).reshape(3,3)), "decoded_box_ne_header")
        lengths=np.diag(box); require(np.max(np.abs(box-np.diag(lengths)))<1e-12 and (lengths>1.2).all(), "box_not_orthorhombic")
        coords=np.asarray(data.x[select],dtype=float)
        result=compute_sites_frame(coords,lengths,N,site_counts,0.600)
        row={"frame_index":frame["frame_index"],"logical_time_ps":frame["time_ps"],"window":"main" if frame["time_ps"]<300000 else "late",
             "concentration_mM":concentration_mM(n_mol,lengths),
             "decoded_site_xyz_f32le_sha256":hashlib.sha256(np.ascontiguousarray(data.x[select],dtype="<f4").tobytes()).hexdigest(),**result}
        header_hash.update(canonical(frame)+b"\n")
        if frame["frame_index"]==30000:
            delta=np.asarray(data.x[:n_solute],dtype=float)-gro_xyz; delta-=lengths*np.round(delta/lengths)
            me=float(np.linalg.norm(delta,axis=1).max())
            qc={"frame_index":30000,"time_ps":float(data.time),"gro_max_peptide_MIC_difference_nm":me,"agreement_within_0_002nm":me<=0.002,"metrics":result}
        else:
            rows.append(row); row_hash.update(canonical(row)+b"\n")
    require(stable(xtc.stat())==stable(before),"xtc_changed_during_sparse_decode")
    require(len(rows)==600 and [r["logical_time_ps"] for r in rows]==list(range(500,600000,1000)), "output_grid_ne")
    layers={}
    for layer,start in (("main",0),("late",300)):
        r=rows[start:start+300]
        layers[layer]={"start_ns":r[0]["logical_time_ps"]/1000,"end_ns":r[-1]["logical_time_ps"]/1000,"run_mean":summarize(r),
                       "blocks":[{"block_index":b,"start_ns":r[b*50]["logical_time_ps"]/1000,"end_ns":r[b*50+49]["logical_time_ps"]/1000,**summarize(r[b*50:(b+1)*50])} for b in range(6)]}
    return scan, layers, qc, header_hash.hexdigest(), row_hash.hexdigest()

runtime={"python":sys.version.split()[0],"numpy":np.__version__,"scipy":scipy.__version__,"MDAnalysis":MDAnalysis.__version__}
host=socket.gethostname(); boot=boot_id()

emit({"event":"READOUT_START","utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"node":NODE,"host":host,"boot_id":boot,"scope":SCOPE,
      "runtime":runtime,"scanner_sha256":SCANNER_SHA,"kernel_sha256":KERNEL_SHA,"declaration_sha256":DECLARATION_SHA,
      "definitions_declaration_sha256":DEFINITIONS_DECLARATION_SHA,"candidate_sha256":CANDIDATE_SHA,"definitions":DEFINITIONS,"n_planned_runs":len(BINDINGS)})
completed=0
try:
 require(host==HOST, "hostname_ne")
 # one-shot node: bind EVERY run first (receipt; ITP/TPR/GRO by sha256; XTC lstat + 56-byte header) so a binding failure stops before any decode
 bound=[]
 for b in BINDINGS:
    t0=time.monotonic(); cpu=time.process_time()
    try: ident,info,select,gro_xyz=bind_run(b)
    except Exception as exc: raise RuntimeError("binding_stop_before_any_decode:"+b["run"]+":"+b["arm"]+":"+type(exc).__name__+":"+str(exc)) from None
    bound.append((b,ident,info,select,gro_xyz,time.process_time()-cpu,time.monotonic()-t0))
 require(len(bound)==len(BINDINGS), "binding_count_ne")
 for b,ident,info,select,gro_xyz,bind_cpu,bind_wall in bound:
    t0=time.monotonic(); cpu=time.process_time()
    emit({"event":"RUN_START","run":b["run"],"arm":b["arm"],"completed":completed})
    scan,layers,qc,hid,rid=decode_and_compute(ident["xtc"]["path"],ident["xtc"],info["natoms"],select,tuple(info["site_counts"]),gro_xyz,info["n_solute"],info["n_molecules_actual_gro"])
    result={"run":b["run"],"run_id":b["run_id"],"sequence":b["sequence"],"replicate":b["replicate"],"arm":b["arm"],"half":b["half"],"model":MODEL_LABEL,
            "status":"EXPLORATORY_MATCHED_GRID_READOUT_PASS_NOT_FORMAL_SCIENCE_AUTH","source_identity":ident,
            "xtc_scan":{k:scan[k] for k in ("file_sha256","frames","natoms","header_grid_digest")},**info,
            "selected_time_grid":{"first_ps":500,"last_ps":599500,"stride_ps":1000,"n_analysis_frames":600,"n_qc_frames":1},
            "frame_identity_digest":hid,"frame_result_digest":rid,"layers":layers,"final_xtc_vs_GRO_qc":qc,"cpu_seconds":bind_cpu+time.process_time()-cpu,"wall_seconds":bind_wall+time.monotonic()-t0}
    completed+=1; emit({"event":"RUN_READOUT_COMPLETE","result":result,"completed":completed})
 emit({"event":"ALL_COMPLETE","n_runs":completed,"wall_seconds":time.monotonic()-started,"utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"no_MD":True,"remote_writes":0})
except Exception as exc:
 emit({"event":"READOUT_STOP_NOT_PRODUCTION_FAILURE","completed":completed,"error":type(exc).__name__+":"+str(exc),"wall_seconds":time.monotonic()-started})

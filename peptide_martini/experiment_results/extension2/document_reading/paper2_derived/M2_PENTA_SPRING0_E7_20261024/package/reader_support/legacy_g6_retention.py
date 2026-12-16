import hashlib,json
NODE='bj1'
HOST='<node-host>'
MODEL='M3'
MODEL_LABEL='adapted-M3'
N=600
ITP_NAME='PEP_0.itp'
SITE_TABLE={'PHE': ['SC1', 'SC2', 'SC3'], 'TYR': ['SC1', 'SC2', 'SC3', 'SC4'], 'TRP': ['SC1', 'SC2', 'SC3', 'SC4', 'SC5']}
AA3={'A': 'ALA', 'C': 'CYS', 'D': 'ASP', 'E': 'GLU', 'F': 'PHE', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'K': 'LYS', 'L': 'LEU', 'M': 'MET', 'N': 'ASN', 'P': 'PRO', 'Q': 'GLN', 'R': 'ARG', 'S': 'SER', 'T': 'THR', 'V': 'VAL', 'W': 'TRP', 'Y': 'TYR'}
RECEIPT_SCHEMA='first-paper-b3-run-receipt-v0.1'
SEED_MANIFEST_DIGEST='841688191a0e7e2ee631294ef47c45c3f0d2686e19283e7e9823ad993c7264a9'
SCOPE='BJ1_M3_B3_B4_s7_s12_7_sequences_partner_retention'
BINDINGS=[{'run': 'FKF_s7', 'run_id': 'runs_panel38/cg_FKF_adapted_m3_path_s7', 'sequence': 'FKF', 'replicate': 's7', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'FKF_s7', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/FKF_s7', 'seeds': {'genion_seed': 1623828028, 'insert_seed': 154298303, 'npt_ld_seed': 1923678125, 'nvt_ld_seed': 430739842, 'production_ld_seed': 1313426090, 'velocity_seed': 345551324}, 'site_counts': [3, 3], 'refs': {'ref_table': {'main': {'A': '13.415856', 'EA_degree': '7.908278', 'O': '0.363640', 'd': '0.616127'}, 'late': {'A': '14.507144', 'EA_degree': '8.705456', 'O': '0.344706', 'd': '0.616412'}}, 'ref_xlayer_EA': {'main': '7.908278', 'late': '8.705456'}}}, {'run': 'FKF_s8', 'run_id': 'runs_panel38/cg_FKF_adapted_m3_path_s8', 'sequence': 'FKF', 'replicate': 's8', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'FKF_s8', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/FKF_s8', 'seeds': {'genion_seed': 1434089954, 'insert_seed': 8652194, 'npt_ld_seed': 1628931284, 'nvt_ld_seed': 1820866580, 'production_ld_seed': 1755125683, 'velocity_seed': 1742964845}, 'site_counts': [3, 3], 'refs': {'ref_table': {'main': {'A': '13.084844', 'EA_degree': '7.661933', 'O': '0.369169', 'd': '0.615945'}, 'late': {'A': '14.474056', 'EA_degree': '8.679144', 'O': '0.345258', 'd': '0.615780'}}, 'ref_xlayer_EA': {'main': '7.661933', 'late': '8.679144'}}}, {'run': 'FKF_s9', 'run_id': 'runs_panel38/cg_FKF_adapted_m3_path_s9', 'sequence': 'FKF', 'replicate': 's9', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'FKF_s9', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/FKF_s9', 'seeds': {'genion_seed': 143881341, 'insert_seed': 1001548715, 'npt_ld_seed': 1469487271, 'nvt_ld_seed': 787176903, 'production_ld_seed': 2133695039, 'velocity_seed': 327521453}, 'site_counts': [3, 3], 'refs': {'ref_table': {'main': {'A': '13.177089', 'EA_degree': '7.726556', 'O': '0.367328', 'd': '0.616614'}, 'late': {'A': '14.387533', 'EA_degree': '8.600867', 'O': '0.348047', 'd': '0.616254'}}, 'ref_xlayer_EA': {'main': '7.726556', 'late': '8.600867'}}}, {'run': 'FKF_s10', 'run_id': 'runs_panel38/cg_FKF_adapted_m3_path_s10', 'sequence': 'FKF', 'replicate': 's10', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'FKF_s10', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/FKF_s10', 'seeds': {'genion_seed': 808704149, 'insert_seed': 1589360103, 'npt_ld_seed': 182763864, 'nvt_ld_seed': 217420289, 'production_ld_seed': 1042690586, 'velocity_seed': 297556028}, 'site_counts': [3, 3], 'refs': {'ref_table': {'main': {'A': '13.324811', 'EA_degree': '7.835056', 'O': '0.365584', 'd': '0.616277'}, 'late': {'A': '14.525278', 'EA_degree': '8.707033', 'O': '0.345417', 'd': '0.616425'}}, 'ref_xlayer_EA': {'main': '7.835056', 'late': '8.707033'}}}, {'run': 'FKF_s11', 'run_id': 'runs_panel38/cg_FKF_adapted_m3_path_s11', 'sequence': 'FKF', 'replicate': 's11', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'FKF_s11', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/FKF_s11', 'seeds': {'genion_seed': 407752973, 'insert_seed': 1587070279, 'npt_ld_seed': 993602424, 'nvt_ld_seed': 1731838364, 'production_ld_seed': 1835905030, 'velocity_seed': 1591607534}, 'site_counts': [3, 3], 'refs': {'ref_table': {'main': {'A': '13.315422', 'EA_degree': '7.824656', 'O': '0.365921', 'd': '0.616058'}, 'late': {'A': '14.345067', 'EA_degree': '8.574378', 'O': '0.348086', 'd': '0.616373'}}, 'ref_xlayer_EA': {'main': '7.824656', 'late': '8.574378'}}}, {'run': 'FKF_s12', 'run_id': 'runs_panel38/cg_FKF_adapted_m3_path_s12', 'sequence': 'FKF', 'replicate': 's12', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'FKF_s12', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/FKF_s12', 'seeds': {'genion_seed': 1775492256, 'insert_seed': 345079089, 'npt_ld_seed': 260983934, 'nvt_ld_seed': 145748462, 'production_ld_seed': 1214877028, 'velocity_seed': 1462610090}, 'site_counts': [3, 3], 'refs': {'ref_table': {'main': {'A': '13.134567', 'EA_degree': '7.691478', 'O': '0.368469', 'd': '0.616239'}, 'late': {'A': '14.497033', 'EA_degree': '8.692044', 'O': '0.345047', 'd': '0.616084'}}, 'ref_xlayer_EA': {'main': '7.691478', 'late': '8.692044'}}}, {'run': 'WDF_s7', 'run_id': 'runs_panel38/cg_WDF_adapted_m3_path_s7', 'sequence': 'WDF', 'replicate': 's7', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'WDF_s7', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WDF_s7', 'seeds': {'genion_seed': 943928698, 'insert_seed': 2001757139, 'npt_ld_seed': 1358853906, 'nvt_ld_seed': 510758514, 'production_ld_seed': 1819248707, 'velocity_seed': 416979415}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '13.532478', 'EA_degree': '7.693867', 'O': '0.391373', 'd': '0.593567'}, 'late': {'A': '14.818589', 'EA_degree': '8.625378', 'O': '0.367448', 'd': '0.594784'}}, 'ref_xlayer_EA': {'main': '7.693867', 'late': '8.625378'}}}, {'run': 'WDF_s8', 'run_id': 'runs_panel38/cg_WDF_adapted_m3_path_s8', 'sequence': 'WDF', 'replicate': 's8', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'WDF_s8', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WDF_s8', 'seeds': {'genion_seed': 628099704, 'insert_seed': 47520393, 'npt_ld_seed': 222156630, 'nvt_ld_seed': 9997304, 'production_ld_seed': 520887702, 'velocity_seed': 2004084577}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '13.786822', 'EA_degree': '7.886322', 'O': '0.387838', 'd': '0.594103'}, 'late': {'A': '15.463411', 'EA_degree': '9.107156', 'O': '0.357401', 'd': '0.595413'}}, 'ref_xlayer_EA': {'main': '7.886322', 'late': '9.107156'}}}, {'run': 'WDF_s9', 'run_id': 'runs_panel38/cg_WDF_adapted_m3_path_s9', 'sequence': 'WDF', 'replicate': 's9', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'WDF_s9', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WDF_s9', 'seeds': {'genion_seed': 119122802, 'insert_seed': 2003139549, 'npt_ld_seed': 250514020, 'nvt_ld_seed': 1668551646, 'production_ld_seed': 1822340574, 'velocity_seed': 711333636}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '13.999689', 'EA_degree': '8.041556', 'O': '0.384367', 'd': '0.593869'}, 'late': {'A': '15.403800', 'EA_degree': '9.065311', 'O': '0.358109', 'd': '0.594649'}}, 'ref_xlayer_EA': {'main': '8.041556', 'late': '9.065311'}}}, {'run': 'WDF_s10', 'run_id': 'runs_panel38/cg_WDF_adapted_m3_path_s10', 'sequence': 'WDF', 'replicate': 's10', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'WDF_s10', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WDF_s10', 'seeds': {'genion_seed': 1312420752, 'insert_seed': 1523304083, 'npt_ld_seed': 1618726743, 'nvt_ld_seed': 1497719298, 'production_ld_seed': 1301086637, 'velocity_seed': 48577105}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '13.935600', 'EA_degree': '7.993367', 'O': '0.384751', 'd': '0.594427'}, 'late': {'A': '15.463411', 'EA_degree': '9.106678', 'O': '0.357396', 'd': '0.595311'}}, 'ref_xlayer_EA': {'main': '7.993367', 'late': '9.106678'}}}, {'run': 'WDF_s11', 'run_id': 'runs_panel38/cg_WDF_adapted_m3_path_s11', 'sequence': 'WDF', 'replicate': 's11', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'WDF_s11', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WDF_s11', 'seeds': {'genion_seed': 643686969, 'insert_seed': 285463225, 'npt_ld_seed': 310057762, 'nvt_ld_seed': 538164159, 'production_ld_seed': 713943058, 'velocity_seed': 845173595}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '13.658322', 'EA_degree': '7.783889', 'O': '0.390820', 'd': '0.593335'}, 'late': {'A': '15.371511', 'EA_degree': '9.034689', 'O': '0.359265', 'd': '0.594769'}}, 'ref_xlayer_EA': {'main': '7.783889', 'late': '9.034689'}}}, {'run': 'WDF_s12', 'run_id': 'runs_panel38/cg_WDF_adapted_m3_path_s12', 'sequence': 'WDF', 'replicate': 's12', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'WDF_s12', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WDF_s12', 'seeds': {'genion_seed': 234463723, 'insert_seed': 526908089, 'npt_ld_seed': 350198542, 'nvt_ld_seed': 1614566008, 'production_ld_seed': 4284360, 'velocity_seed': 1861104803}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '13.872233', 'EA_degree': '7.941767', 'O': '0.386247', 'd': '0.594236'}, 'late': {'A': '15.658556', 'EA_degree': '9.251367', 'O': '0.354213', 'd': '0.595251'}}, 'ref_xlayer_EA': {'main': '7.941767', 'late': '9.251367'}}}, {'run': 'WFD_s7', 'run_id': 'runs_panel38/cg_WFD_adapted_m3_path_s7', 'sequence': 'WFD', 'replicate': 's7', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'WFD_s7', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WFD_s7', 'seeds': {'genion_seed': 2143019402, 'insert_seed': 310408277, 'npt_ld_seed': 374057602, 'nvt_ld_seed': 119263490, 'production_ld_seed': 59539145, 'velocity_seed': 2013698844}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '11.665544', 'EA_degree': '9.570367', 'O': '0.173550', 'd': '1.118325'}, 'late': {'A': '13.186278', 'EA_degree': '10.812433', 'O': '0.185261', 'd': '1.131275'}}, 'ref_xlayer_EA': {'main': '9.570367', 'late': '10.812433'}}}, {'run': 'WFD_s8', 'run_id': 'runs_panel38/cg_WFD_adapted_m3_path_s8', 'sequence': 'WFD', 'replicate': 's8', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'WFD_s8', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WFD_s8', 'seeds': {'genion_seed': 961160280, 'insert_seed': 1643553721, 'npt_ld_seed': 263041465, 'nvt_ld_seed': 868076144, 'production_ld_seed': 1633919720, 'velocity_seed': 1190737758}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '11.746511', 'EA_degree': '9.731789', 'O': '0.164022', 'd': '1.116339'}, 'late': {'A': '12.992111', 'EA_degree': '10.799667', 'O': '0.165959', 'd': '1.126566'}}, 'ref_xlayer_EA': {'main': '9.731789', 'late': '10.799667'}}}, {'run': 'WFD_s9', 'run_id': 'runs_panel38/cg_WFD_adapted_m3_path_s9', 'sequence': 'WFD', 'replicate': 's9', 'arm': 'M3_B3', 'half': 'B3', 'physical_dir': 'WFD_s9', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WFD_s9', 'seeds': {'genion_seed': 2096457161, 'insert_seed': 378244176, 'npt_ld_seed': 938005898, 'nvt_ld_seed': 872048790, 'production_ld_seed': 862774702, 'velocity_seed': 1731286153}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '11.834511', 'EA_degree': '9.717556', 'O': '0.174995', 'd': '1.120614'}, 'late': {'A': '13.166711', 'EA_degree': '10.861144', 'O': '0.179076', 'd': '1.132744'}}, 'ref_xlayer_EA': {'main': '9.717556', 'late': '10.861144'}}}, {'run': 'WFD_s10', 'run_id': 'runs_panel38/cg_WFD_adapted_m3_path_s10', 'sequence': 'WFD', 'replicate': 's10', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'WFD_s10', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WFD_s10', 'seeds': {'genion_seed': 362625467, 'insert_seed': 1447382773, 'npt_ld_seed': 2027496532, 'nvt_ld_seed': 1394071935, 'production_ld_seed': 87955913, 'velocity_seed': 1348186032}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '11.745489', 'EA_degree': '9.665456', 'O': '0.171764', 'd': '1.119260'}, 'late': {'A': '13.196656', 'EA_degree': '10.944611', 'O': '0.172360', 'd': '1.130687'}}, 'ref_xlayer_EA': {'main': '9.665456', 'late': '10.944611'}}}, {'run': 'WFD_s11', 'run_id': 'runs_panel38/cg_WFD_adapted_m3_path_s11', 'sequence': 'WFD', 'replicate': 's11', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'WFD_s11', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WFD_s11', 'seeds': {'genion_seed': 944623303, 'insert_seed': 238459667, 'npt_ld_seed': 1916507815, 'nvt_ld_seed': 1937694261, 'production_ld_seed': 501429536, 'velocity_seed': 2017816747}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '11.922444', 'EA_degree': '9.812300', 'O': '0.172237', 'd': '1.119522'}, 'late': {'A': '13.421133', 'EA_degree': '11.089778', 'O': '0.176842', 'd': '1.131968'}}, 'ref_xlayer_EA': {'main': '9.812300', 'late': '11.089778'}}}, {'run': 'WFD_s12', 'run_id': 'runs_panel38/cg_WFD_adapted_m3_path_s12', 'sequence': 'WFD', 'replicate': 's12', 'arm': 'M3_B4', 'half': 'B4', 'physical_dir': 'WFD_s12', 'dir': '<node>/first_paper_b3_m3_runs_v0_1/WFD_s12', 'seeds': {'genion_seed': 540144839, 'insert_seed': 1167678555, 'npt_ld_seed': 618209928, 'nvt_ld_seed': 1566892712, 'production_ld_seed': 2013741094, 'velocity_seed': 23361528}, 'site_counts': [5, 3], 'refs': {'ref_table': {'main': {'A': '11.932089', 'EA_degree': '9.850289', 'O': '0.168199', 'd': '1.119009'}, 'late': {'A': '13.315244', 'EA_degree': '11.021700', 'O': '0.173443', 'd': '1.130671'}}, 'ref_xlayer_EA': {'main': '9.850289', 'late': '11.021700'}}}]
LAGS_NS=(1, 3, 10, 30, 100)
N_STARTS=200
STRATA=(('1-4', 1, 4), ('5-8', 5, 8), ('9-12', 9, 12), ('>=13', 13, None))
DECLARATION_SHA='4ca937c92dd01229737a8d56821c2e0629a39915f1b96963a0399c3dd20805ad'
SCAN_SOURCE='"""Strict physical XTC time-grid evidence shared by M3 smoke and production.\n\nThe public producer is path-only.  It runs exactly ``gmx check -f <xtc>`` and\nindependently scans every XTC/XDR frame header from the bound physical file.\nGROMACS progress output is deliberately treated as a sparse progress display,\nnot as a complete frame list.  Complete-grid authority comes from the XTC\nheaders, while the fixed ``gmx check`` transcript must independently report the\nsame frame count, cadence, atom count, first frame, and last frame.\n\nNo trajectory coordinates are decoded, no third-party package is imported, and\nthis module never opens an output file.\n"""\nfrom __future__ import annotations\n\nimport hashlib\nimport io\nimport json\nimport math\nimport os\nimport re\nimport stat\nimport struct\nimport subprocess\n\n\nEVIDENCE_SCHEMA = "adapted-m3-physical-xtc-grid-evidence-v0.1"\nSCAN_SCHEMA = "adapted-m3-streaming-xtc-xdr-header-scan-v0.1"\nCHECK_SCHEMA = "adapted-m3-gmx-check-structured-transcript-v0.1"\nXTC_MAGIC = 1995\n_SHA_RE = re.compile(r"^[0-9a-f]{64}$")\n_NUMBER = r"[-+]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[Ee][-+]?\\d+)?"\n_READING_RE = re.compile(\n    r"Reading\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_LAST_RE = re.compile(r"Last\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_ATOM_RE = re.compile(r"(?m)^\\s*#\\s*Atoms\\s+(\\d+)\\s*$")\n_SUMMARY_RE = re.compile(\n    r"(?m)^\\s*(Step|Time|Coords|Box)\\s+(\\d+)\\s+(%s)\\s*$" % _NUMBER)\n\n\nclass XtcPhysicalGridError(Exception):\n    """Fail-closed refusal in physical XTC grid validation."""\n\n\ndef _require(condition, reason):\n    if not condition:\n        raise XtcPhysicalGridError(reason)\n\n\ndef _sha(raw):\n    return hashlib.sha256(bytes(raw)).hexdigest()\n\n\ndef _canonical(value):\n    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,\n                      allow_nan=False).encode("utf-8")\n\n\ndef _is_sha(value):\n    return isinstance(value, str) and _SHA_RE.fullmatch(value) is not None\n\n\ndef _exact_int(value, where, *, positive=False):\n    _require(type(value) is int, "%s_not_int" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return value\n\n\ndef _finite_number(value, where, *, positive=False):\n    _require(type(value) in (int, float) and math.isfinite(value), "%s_not_finite" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return float(value)\n\n\nclass _HashedReader:\n    def __init__(self, stream, size):\n        self.stream = stream\n        self.size = size\n        self.offset = 0\n        self.hasher = hashlib.sha256()\n\n    def read_exact(self, count, where):\n        _require(type(count) is int and count >= 0, "xtc_read_count_invalid:%s" % where)\n        _require(self.offset + count <= self.size, "xtc_payload_past_eof:%s" % where)\n        chunks, remaining = [], count\n        while remaining:\n            chunk = self.stream.read(min(remaining, 1024 * 1024))\n            _require(isinstance(chunk, (bytes, bytearray)) and chunk,\n                     "xtc_short_read:%s" % where)\n            chunks.append(bytes(chunk))\n            self.hasher.update(chunk)\n            self.offset += len(chunk)\n            remaining -= len(chunk)\n        return b"".join(chunks)\n\n    def read_magic_or_eof(self):\n        if self.offset == self.size:\n            return None\n        return self.read_exact(4, "magic")\n\n\ndef _scan_stream(stream, size, *, expected_size, expected_sha256, expected_frames,\n                 expected_step_delta, expected_time_delta_ps):\n    """Private pure core used by both path validation and deterministic tests."""\n    _exact_int(size, "xtc_size")\n    _exact_int(expected_size, "expected_xtc_size", positive=True)\n    _require(size == expected_size, "xtc_size_ne_expected")\n    _require(_is_sha(expected_sha256), "expected_xtc_sha256_invalid")\n    _exact_int(expected_frames, "expected_frames", positive=True)\n    _exact_int(expected_step_delta, "expected_step_delta", positive=True)\n    cadence = _finite_number(expected_time_delta_ps, "expected_time_delta_ps", positive=True)\n\n    reader = _HashedReader(stream, size)\n    frame_index = 0\n    natoms_fixed = None\n    first_step = first_time = last_step = last_time = None\n    grid_hasher = hashlib.sha256()\n    while True:\n        magic_raw = reader.read_magic_or_eof()\n        if magic_raw is None:\n            break\n        magic = struct.unpack(">i", magic_raw)[0]\n        _require(magic == XTC_MAGIC, "xtc_magic_ne_1995:%d" % frame_index)\n        natoms = struct.unpack(">i", reader.read_exact(4, "natoms"))[0]\n        step = struct.unpack(">i", reader.read_exact(4, "step"))[0]\n        time_ps = struct.unpack(">f", reader.read_exact(4, "time"))[0]\n        box = struct.unpack(">9f", reader.read_exact(36, "box"))\n        _require(natoms > 0, "xtc_natoms_not_positive:%d" % frame_index)\n        if natoms_fixed is None:\n            natoms_fixed = natoms\n        _require(natoms == natoms_fixed, "xtc_natoms_drift:%d" % frame_index)\n        _require(math.isfinite(time_ps), "xtc_time_not_finite:%d" % frame_index)\n        _require(all(math.isfinite(value) for value in box),\n                 "xtc_box_not_finite:%d" % frame_index)\n        expected_step = frame_index * expected_step_delta\n        expected_time = frame_index * cadence\n        _require(step == expected_step, "xtc_step_grid_ne_expected:%d:%d/%d" %\n                 (frame_index, step, expected_step))\n        _require(time_ps == expected_time, "xtc_time_grid_ne_expected:%d:%.9g/%.9g" %\n                 (frame_index, time_ps, expected_time))\n\n        coordinate_count = struct.unpack(">i", reader.read_exact(4, "coordinate_count"))[0]\n        _require(coordinate_count == natoms,\n                 "xtc_coordinate_count_ne_natoms:%d" % frame_index)\n        if coordinate_count <= 9:\n            coords = struct.unpack(">%df" % (3 * coordinate_count),\n                                   reader.read_exact(12 * coordinate_count, "coordinates"))\n            _require(all(math.isfinite(value) for value in coords),\n                     "xtc_coordinate_not_finite:%d" % frame_index)\n        else:\n            precision = struct.unpack(">f", reader.read_exact(4, "precision"))[0]\n            _require(math.isfinite(precision) and precision > 0,\n                     "xtc_precision_not_finite_positive:%d" % frame_index)\n            reader.read_exact(24, "minmax_ints")\n            smallidx = struct.unpack(">i", reader.read_exact(4, "smallidx"))[0]\n            _require(smallidx >= 0, "xtc_smallidx_negative:%d" % frame_index)\n            compressed_size = struct.unpack(">i", reader.read_exact(4, "compressed_size"))[0]\n            _require(compressed_size > 0, "xtc_compressed_size_not_positive:%d" % frame_index)\n            padded = (compressed_size + 3) & ~3\n            reader.read_exact(padded, "compressed_payload")\n\n        if frame_index == 0:\n            first_step, first_time = step, time_ps\n        last_step, last_time = step, time_ps\n        grid_hasher.update(struct.pack(">qii f", frame_index, natoms, step, time_ps))\n        frame_index += 1\n\n    _require(reader.offset == size, "xtc_scan_end_offset_ne_file_size")\n    _require(frame_index == expected_frames,\n             "xtc_frame_count_ne_expected:%d/%d" % (frame_index, expected_frames))\n    observed_sha = reader.hasher.hexdigest()\n    _require(observed_sha == expected_sha256, "xtc_sha256_ne_expected")\n    return {"schema": SCAN_SCHEMA, "file_size": size, "file_sha256": observed_sha,\n            "frames": frame_index, "natoms": natoms_fixed,\n            "first_step": first_step, "last_step": last_step,\n            "first_time_ps": first_time, "last_time_ps": last_time,\n            "step_delta": expected_step_delta, "time_delta_ps": cadence,\n            "end_offset": reader.offset, "header_grid_digest": grid_hasher.hexdigest()}\n\n\ndef _scan_bytes(raw, **expected):\n    _require(isinstance(raw, (bytes, bytearray)), "xtc_bytes_not_bytes")\n    return _scan_stream(io.BytesIO(bytes(raw)), len(raw), **expected)\n\n\ndef _parse_check_text(text, scan, *, expected_frames, expected_time_delta_ps):\n    _require(isinstance(text, str) and text, "gmx_check_text_empty")\n    normalized = text.replace("\\r", "\\n")\n    readings = [(int(index), float(time_ps)) for index, time_ps in _READING_RE.findall(normalized)]\n    _require(readings, "gmx_check_reading_rows_empty")\n    _require(readings[0] == (0, 0.0), "gmx_check_first_reading_ne_zero")\n    _require(all(b[0] > a[0] for a, b in zip(readings, readings[1:])),\n             "gmx_check_reading_frames_not_strict_increasing")\n    cadence = float(expected_time_delta_ps)\n    for index, time_ps in readings:\n        _require(index < expected_frames and time_ps == index * cadence,\n                 "gmx_check_progress_row_ne_grid:%d" % index)\n    _require(readings[-1] == (expected_frames - 1, (expected_frames - 1) * cadence),\n             "gmx_check_last_reading_ne_expected")\n\n    last_rows = [(int(index), float(time_ps)) for index, time_ps in _LAST_RE.findall(normalized)]\n    _require(len(last_rows) == 1, "gmx_check_last_frame_ne_exactly_one")\n    _require(last_rows[0] == readings[-1], "gmx_check_last_frame_ne_last_reading")\n    atom_rows = [int(value) for value in _ATOM_RE.findall(normalized)]\n    _require(atom_rows == [scan["natoms"]], "gmx_check_atom_count_ne_scan")\n\n    summary = {}\n    for role, frames, timestep in _SUMMARY_RE.findall(normalized):\n        _require(role not in summary, "gmx_check_summary_duplicate:%s" % role)\n        summary[role] = {"frames": int(frames), "timestep_ps": float(timestep)}\n    _require(set(summary) == {"Step", "Time", "Coords", "Box"},\n             "gmx_check_summary_roles_ne_exact")\n    for role, row in summary.items():\n        _require(row == {"frames": expected_frames, "timestep_ps": cadence},\n                 "gmx_check_summary_ne_expected:%s" % role)\n    return {"progress_rows": len(readings),\n            "first_progress": {"frame": readings[0][0], "time_ps": readings[0][1]},\n            "last_progress": {"frame": readings[-1][0], "time_ps": readings[-1][1]},\n            "last_frame": {"frame": last_rows[0][0], "time_ps": last_rows[0][1]},\n            "summary": summary}\n\n\ndef _validate_check_capture(capture, scan, *, expected_argv, expected_frames,\n                            expected_time_delta_ps):\n    _require(isinstance(capture, dict), "gmx_check_capture_not_map")\n    argv = capture.get("argv")\n    _require(argv == list(expected_argv), "gmx_check_argv_ne_expected")\n    _require(type(capture.get("rc")) is int and capture["rc"] == 0, "gmx_check_rc_ne_zero")\n    stdout = capture.get("raw_stdout_text", capture.get("stdout_text"))\n    stderr = capture.get("raw_stderr_text", "")\n    _require(isinstance(stdout, str) and isinstance(stderr, str), "gmx_check_raw_text_not_str")\n    if "raw_stdout_sha256" in capture:\n        _require(capture["raw_stdout_sha256"] == _sha(stdout.encode("utf-8")),\n                 "gmx_check_stdout_sha_ne")\n    if "raw_stderr_sha256" in capture:\n        _require(capture["raw_stderr_sha256"] == _sha(stderr.encode("utf-8")),\n                 "gmx_check_stderr_sha_ne")\n    parsed = _parse_check_text(stdout + "\\n" + stderr, scan,\n                               expected_frames=expected_frames,\n                               expected_time_delta_ps=expected_time_delta_ps)\n    return {"schema": CHECK_SCHEMA, "argv": list(argv), "rc": 0,\n            "raw_stdout_text": stdout, "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n            "raw_stderr_text": stderr, "raw_stderr_sha256": _sha(stderr.encode("utf-8")),\n            **parsed}\n\n\ndef _verify_bytes_and_capture(raw, capture, *, expected_relpath, expected_size,\n                              expected_sha256, expected_frames, expected_step_delta,\n                              expected_time_delta_ps, expected_argv):\n    scan = _scan_bytes(raw, expected_size=expected_size, expected_sha256=expected_sha256,\n                       expected_frames=expected_frames,\n                       expected_step_delta=expected_step_delta,\n                       expected_time_delta_ps=expected_time_delta_ps)\n    check = _validate_check_capture(capture, scan, expected_argv=expected_argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": expected_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames,\n                             "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef _canonical_absolute_file(path, where):\n    _require(isinstance(path, str) and path.startswith("/"), "%s_not_absolute" % where)\n    _require(path == os.path.realpath(path), "%s_not_canonical" % where)\n    try:\n        info = os.lstat(path)\n    except OSError as exc:\n        raise XtcPhysicalGridError("%s_missing:%s" % (where, exc)) from exc\n    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),\n             "%s_not_regular_nonsymlink" % where)\n    return info\n\n\ndef _scan_path(path, **expected):\n    info = _canonical_absolute_file(path, "xtc_path")\n    with open(path, "rb", buffering=1024 * 1024) as stream:\n        return _scan_stream(stream, info.st_size, **expected)\n\n\ndef capture_and_verify_xtc_grid(*, xtc_path, gmx_realpath, cwd, xtc_relpath, evidence_env,\n                                expected_size, expected_sha256, expected_frames,\n                                expected_step_delta, expected_time_delta_ps):\n    """Produce physical grid evidence using only bound paths and a fixed read-only command.\n\n    There is intentionally no runner, transcript, stdout, or times-text parameter.\n    """\n    _canonical_absolute_file(xtc_path, "xtc_path")\n    _canonical_absolute_file(gmx_realpath, "gmx_realpath")\n    _require(os.access(gmx_realpath, os.X_OK), "gmx_realpath_not_executable")\n    _require(isinstance(cwd, str) and cwd.startswith("/") and cwd == os.path.realpath(cwd)\n             and os.path.isdir(cwd) and not os.path.islink(cwd), "xtc_cwd_not_canonical_directory")\n    _require(isinstance(xtc_relpath, str) and xtc_relpath and not xtc_relpath.startswith("/")\n             and ".." not in xtc_relpath.split("/") and "\\\\" not in xtc_relpath,\n             "xtc_relpath_invalid")\n    _require(os.path.join(cwd, xtc_relpath) == xtc_path, "xtc_path_ne_cwd_relpath")\n    _require(isinstance(evidence_env, dict) and evidence_env\n             and all(isinstance(k, str) and k and isinstance(v, str)\n                     for k, v in evidence_env.items()), "evidence_env_invalid")\n    _require(evidence_env.get("GMX_MAXBACKUP") == "-1", "evidence_env_gmx_maxbackup_ne_minus_one")\n    argv = [gmx_realpath, "check", "-f", xtc_relpath]\n    try:\n        proc = subprocess.run(argv, cwd=cwd, env=dict(evidence_env), stdin=subprocess.DEVNULL,\n                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)\n    except OSError as exc:\n        raise XtcPhysicalGridError("gmx_check_launch_failed:%s" % exc) from exc\n    try:\n        stdout, stderr = proc.stdout.decode("utf-8"), proc.stderr.decode("utf-8")\n    except UnicodeDecodeError as exc:\n        raise XtcPhysicalGridError("gmx_check_output_not_utf8") from exc\n    scan = _scan_path(xtc_path, expected_size=expected_size, expected_sha256=expected_sha256,\n                      expected_frames=expected_frames, expected_step_delta=expected_step_delta,\n                      expected_time_delta_ps=expected_time_delta_ps)\n    capture = {"argv": argv, "rc": proc.returncode,\n               "raw_stdout_text": stdout, "raw_stderr_text": stderr,\n               "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n               "raw_stderr_sha256": _sha(stderr.encode("utf-8"))}\n    check = _validate_check_capture(capture, scan, expected_argv=argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": xtc_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames, "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef validate_persisted_xtc_grid(*, xtc_path, evidence_path):\n    """Read an evidence file by path, then rehash and rescan its physical XTC."""\n    _canonical_absolute_file(evidence_path, "xtc_evidence_path")\n    with open(evidence_path, "rb") as stream:\n        raw_evidence = stream.read()\n    try:\n        evidence = json.loads(raw_evidence.decode("utf-8"))\n    except (UnicodeDecodeError, json.JSONDecodeError) as exc:\n        raise XtcPhysicalGridError("xtc_evidence_not_utf8_json") from exc\n    _require(_canonical(evidence) + b"\\n" == raw_evidence,\n             "xtc_evidence_not_canonical_plus_lf")\n    _require(isinstance(evidence, dict) and evidence.get("schema") == EVIDENCE_SCHEMA,\n             "xtc_evidence_schema_ne")\n    claimed = evidence.get("evidence_digest")\n    unsigned = {k: v for k, v in evidence.items() if k != "evidence_digest"}\n    _require(_is_sha(claimed) and claimed == _sha(_canonical(unsigned)), "xtc_evidence_digest_ne")\n    artifact, expected = evidence.get("artifact"), evidence.get("expected")\n    _require(isinstance(artifact, dict) and set(artifact) == {"relpath", "size", "sha256"},\n             "xtc_evidence_artifact_keys_ne")\n    _require(isinstance(expected, dict)\n             and set(expected) == {"frames", "step_delta", "time_delta_ps"},\n             "xtc_evidence_expected_keys_ne")\n    scan = _scan_path(xtc_path, expected_size=artifact["size"],\n                      expected_sha256=artifact["sha256"], expected_frames=expected["frames"],\n                      expected_step_delta=expected["step_delta"],\n                      expected_time_delta_ps=expected["time_delta_ps"])\n    _require(scan == evidence.get("scan"), "xtc_evidence_scan_ne_physical")\n    check = _validate_check_capture(evidence.get("gmx_check"), scan,\n                                    expected_argv=evidence["gmx_check"].get("argv", []),\n                                    expected_frames=expected["frames"],\n                                    expected_time_delta_ps=expected["time_delta_ps"])\n    _require(check == evidence.get("gmx_check"), "xtc_evidence_check_ne_validated")\n    return evidence\n\n\n__all__ = ["EVIDENCE_SCHEMA", "XtcPhysicalGridError", "capture_and_verify_xtc_grid",\n           "validate_persisted_xtc_grid"]\n'
SCANNER_SHA='521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3'
KERNEL_SHA='c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416'
DEFINITIONS_DECLARATION_SHA='745b124e2ccfe6b23aae9563acb51a42c95051aace55ea69751f794433ab1b31'
CANDIDATE_SHA='__FILLED_AT_EXECUTE__'
DEFINITIONS={'kind': "second-paper exploratory lagged partner-retention readout (note 2026-09-30, FINAL 30c) of the 0.15 M (N=600) adapted-M3 B3/B4 arms, G1 KFF FKF FFK, G4 KWW WKW, G6 WDF WFD: the low read's A/partners/O/d kept for the regression gates, plus the lagged identity retention of each peptide's aromatic partner set; not formal science derivation", 'scope': 'note §1: 7 sequences x B3 s7-s9 + B4 s10-s12 = 42 runs (bj1 18: FKF WDF WFD; m3 24: KFF FFK KWW WKW); a directed explanatory read of an observed relation, not a blind validation; adapted-M3 only, no cross-model statement', 'contact': 'cross-peptide aromatic side-chain site MIC distance <= 0.600 nm; dedup residue pair then peptide pair', 'sites': 'declaration 2026-09-10 §2 table: M2 PHE SC1-3/TYR SC1-3/TRP SC1-4; adapted-M3 PHE SC1-3/TYR SC1-4/TRP SC1-5 (SC3 zero-mass virtual site kept); order peptide -> residue -> site; site identity checked per run against the sha-bound ITP (exact side-chain bead set, unique names) and recorded per run with the ITP masses (aromatic_residues). A PHE-only run does not exercise the TYR/TRP paths: the first run read that contains Y/W (e.g. YWK: Y and W, and the M3 virtual-site path) is where they are first checked on real data. A smoke pass shows wiring only, not force-field physics', 'frames': 'every grid frame enters the site readout whatever its D/F/P state; no paper-1 kappa2 eligibility filter; no frame skipped', 'O': "per peptide |intersection|/|union| of the two aromatic residues' partner-peptide sets; union non-empty with empty intersection (only one aromatic residue has partners) gives O = 0, a legal value; only an empty union is missing", 'O_missing': 'empty partner union missing, never 0, never imputed; a window with no O-covered frame keeps O missing (the run is not dropped)', 'coverage': 'two layers per window and per block: O_coverage_fraction = per-frame fraction of peptides with a non-empty partner union (equal-frame mean) and O_frames_with_coverage = number of frames with a defined O; high O with low coverage means few partnered peptides share partners, not that the whole box does', 'd': "defined for every peptide with exactly two aromatic residues whose site identity and geometry checks pass; MIC distance between the equal-weight site centres of its two aromatic residues; not missing for lack of contact partners; guards diameter<1nm, centre distance<3nm, |disp|<L/4; a geometry or read failure on any decoded frame (the 600 ns QC frame included) stops the node and is recorded as READOUT_STOP after that run's RUN_START; no bad frame is skipped to form a complete endpoint", 'd_endpoint': 'distance_mean_nm: per-frame mean over all peptides, then the equal-frame mean over the window (fixed; not the median)', 'windows': {'main_ps': [500, 299500], 'late_ps': [300500, 599500], 'stride_ps': 1000, 'frames_per_window': 300, 'block_frames': 50, 'blocks_per_window': 6, 'qc_frame_ps': 600000, 'qc_frame': '600 ns frame used only for the final XTC-vs-GRO check, in neither window; the geometry guard still applies'}, 'aggregation': 'per frame, the O mean over peptides with a non-empty partner union; each block and the whole window separately average their non-missing frames with equal frame weight; the run endpoint is the whole-window valid-frame mean, the six blocks report the time distribution only and never reweight the run endpoint; each batch weights its three runs equally and keeps per-run values and ranges (judge); independent runs are the replicate unit, frames, blocks and the two windows of one run are not; no frame-IID inference', 'concentration': "per frame N_actual*1000/(0.602214076*V_frame) mM, V_frame from that frame's box; N_actual counted in the sha-bound GRO (peptide-residue atoms / beads per peptide), required equal to the receipt and to the nominal N=600 (0.15 M design, recorded as n_molecules_nominal); each window (main, late) and each block reports the equal-frame mean of the per-frame values over all its 300/50 frames (the 600 ns QC frame excluded)", 'not_applicable': 'O and d not applicable (not read, never filled with 0): zero_aromatic: GGG KTS SKS; single_aromatic: AMF KWS KWT LLW QYQ WLL YQQ', 'E_A': "set of unordered peptide pairs with at least one cross-peptide aromatic side-chain site contact <= 0.600 nm (the frozen kernel's contact test; residue pairs deduplicated to peptide pairs); 2|E_A|/N is the existing aromatic partner degree; here a regression quantity only", 'partner_ids': 'a partner is the topology-order molecule index of the peptide (the site selection is peptide-major: the atoms of molecule m are bpp*m .. bpp*m+bpp-1 in the sha-bound GRO/XTC), the same id in every frame; never renumbered by a per-frame cluster, component or position', 'N_i': "N_i(t): aromatic partner set of peptide i at grid time t = union of the partner-peptide sets of its two aromatic residues' sites (0.600 nm, cross-peptide, deduplicated to peptides); every D/F/P frame, no finite-shape eligibility filter", 'S_i': "S_i(t): shared partner set = the peptides that are partners of both aromatic residues' sites of i at t", 'R': 'R_i(t,tau) = |N_i(t) ∩ N_i(t+tau)| / |N_i(t)| (initial partner identity retention); a partner added later does not lower it; empty N_i(t) -> missing, never 0 (coverage reported); non-empty N_i(t) with empty N_i(t+tau) -> 0', 'C_grid': '1-ns grid whole-course presence fraction: the share of N_i(t) present at every grid point t, t+1 ns, ..., t+tau; start, denominator and contact definition as R; true continuous retention <= C_grid <= R; not an estimate of how long a contact lasts; at tau = 1 ns it equals R by construction and is not a second piece of evidence', 'R_shared': 'shared partner identity retention |S_i(t) ∩ S_i(t+tau)| / |S_i(t)|; empty S_i(t) -> missing, later empty -> 0, coverage reported; companion only (no continuous-duration fit, no success gate); alone it does not show that both-site contact held in between', 'lags_ns': [1, 3, 10, 30, 100], 'starts': 'the same 200 start points for every lag: main 0.5-199.5 ns, late 300.5-499.5 ns (1-ns grid); t+tau stays inside the window (main <= 299.5 ns, late <= 599.5 ns); every intermediate grid frame is decoded (a decode or geometry failure stops the node), so every start has a complete grid; only the retention start range is new, the O and d windows are unchanged', 'strata': 'R conditioned on the current partner count |N_i(t)| in the fixed bins 1-4, 5-8, 9-12, >=13 (never re-binned on results); per bin the main value, companion, coverage, valid starts, valid peptide-starts and raw sums; a conditional comparison, not a decomposition', 'retention_aggregation': 'MAIN (time-equal): per start, the mean over peptides with a non-empty initial set (R_shared: a non-empty initial shared set), then the equal-weight mean over valid starts (starts with at least one such peptide); COMPANION: sum of retained (C_grid: grid-present) partners / sum of initial partners over the same records, weights partner-rich records more, reported only; no third form; valid starts, valid peptide-starts, coverage = valid peptide-starts / (N x starts) and raw sums are reported; a window without a valid start keeps the value missing with its reason; independent unit = run (peptides and frames are not independent replicates)', 'retention_blocks': 'the six 50-ns blocks of each window by the start time; blocks 5 and 6 (main 200.5-299.5 ns, late 500.5-599.5 ns) contain no start and are marked not_applicable, never 0; blocks only report and never reweight the run value', 'retention_invariant': "per (peptide, start, lag): 0 <= C_grid <= R <= 1 on the same initial set, C_grid == R at tau = 1 ns, 0 <= R_shared <= 1; any violation stops the node (READOUT_STOP) before that run's record", 'regression_gates': "per run, any mismatch stops the node (READOUT_STOP) and that run's new quantities are not emitted: A, 2|E_A|/N, O, d run endpoints (main and late) == LOW_B34_full_table_20260928 to 6 decimals; 2|E_A|/N (main and late) == the cross-layer tables' 2|E_A|/N (LOW_XLAYER_20260929/tables_20260929/runs.tsv) to 6 decimals; per frame the partner sets == the frozen kernel's residue-pair count, peptide-pair count, partner-union degree, covered peptides and O (exact)", 'output': 'only window, block and run aggregates leave the node; no per-frame partner identity is emitted or written', 'priority': 'A/Z MD first (note §5, 30c): the remote interpreter runs under nice -n 19 (and ionice -c3 -t where ionice exists) on every node; the pre-claim probe and the program require niceness >= 19; one process per node, runs serial, no threads; first failure stops, no automatic retry', 'interpretation': 'readings and wording limits are those of note §2-§4 (bound by declaration_sha256); this payload applies none of them', 'reproduction_criterion': 'per the new-arm pre-read declaration bound by declaration_sha256; not applied by this payload'}

import os, sys, datetime, time, struct, socket, statistics, shutil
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
def current_niceness(): return os.nice(0)

def site_partner_sets(xyz, box, n, site_counts, cutoff=0.600):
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
    return len(keys),E_A,partners
def partner_keys_frame(coords, lengths, site_counts, kernel_result):
    # note §2/§5: N_i(t) = union of the two aromatic sites' partner-peptide sets, S_i(t) = partners of both sites, from the frozen
    # kernel's contact test (site_partner_sets, unchanged) and checked in every frame against the kernel's own residue-pair count,
    # peptide-pair count, partner-union degree, covered peptides and O (exact); any mismatch stops the node. Identity (30c): a partner
    # is the topology-order molecule index (peptide-major site selection bpp*m+i), the same id in every frame; no per-frame cluster or
    # position relabelling. Returned as sorted keys i*N+j (peptide i, partner j) and |E_A|; nothing per frame leaves the node.
    R,E_A,part=site_partner_sets(coords,lengths,N,site_counts)
    require(R==kernel_result["residue_pair_count"] and len(E_A)==kernel_result["molecule_pair_count"], "E_A_ne_frozen_kernel_counts")
    union=np.array([len(a|b) for a,b in part],dtype=np.int64); inter=np.array([len(a&b) for a,b in part],dtype=np.int64); covered=union>0
    require(int(union.sum())==2*len(E_A) and int(covered.sum())==kernel_result["O_covered_peptides"], "partner_sets_ne_frozen_kernel")
    O=float(np.mean(inter[covered]/union[covered])) if covered.any() else None
    require(O==kernel_result["O_mean_covered_peptides"], "O_from_partner_sets_ne_frozen_kernel")
    ku=np.array(sorted(i*N+j for i,(a,b) in enumerate(part) for j in a|b),dtype=np.int64)
    ks=np.array(sorted(i*N+j for i,(a,b) in enumerate(part) for j in a&b),dtype=np.int64)
    require(len(ku)==int(union.sum()) and len(ks)==int(inter.sum()) and bool(np.all(ku//N!=ku%N))
            and np.array_equal(np.sort((ku%N)*N+ku//N),ku), "partner_ids_not_symmetric_molecule_indices")
    return ku,ks,len(E_A)
def isin_sorted(a, b):
    # membership of each key of a in the sorted unique key array b
    if not len(a) or not len(b): return np.zeros(len(a),dtype=bool)
    return b[np.minimum(np.searchsorted(b,a),len(b)-1)]==a
def grid_runs(ku):
    # C_grid support: per frame and key, the number of consecutive 1-ns grid frames, from this frame on and within the window, in
    # which the same (peptide, partner) key is present; a partner is present at every grid point t..t+tau iff its run >= tau+1
    runs=[None]*len(ku); runs[-1]=np.ones(len(ku[-1]),dtype=np.int64)
    for k in range(len(ku)-2,-1,-1):
        a,b=ku[k],ku[k+1]; hit=isin_sorted(a,b); nxt=np.zeros(len(a),dtype=np.int64)
        if hit.any(): nxt[hit]=runs[k+1][np.searchsorted(b,a[hit])]
        runs[k]=1+nxt
    return runs
def retention_invariant(n0, r, c, s0, sr, tau, where):
    # note §5 (30c): per (peptide, start, lag) 0 <= C_grid <= R <= 1 on the same initial set (integer form 0 <= c <= r <= n0), C_grid ==
    # R at tau = 1, and 0 <= R_shared <= 1 (0 <= sr <= s0); a violation stops the node
    require(bool(((0<=c)&(c<=r)&(r<=n0)).all()) and bool(((0<=sr)&(sr<=s0)).all()) and (tau!=1 or bool((c==r).all())),
            "retention_invariant_violated:"+where)
def retention_start(ku, ks, runs, s, tau):
    # one start slot s and lag tau (grid frames) of one window; per peptide: n0 = |N_i(t)|, r = |N_i(t) ∩ N_i(t+tau)|, c = partners
    # of N_i(t) present at every grid point t..t+tau, s0 = |S_i(t)|, sr = |S_i(t) ∩ S_i(t+tau)|
    K0=ku[s]; i0=K0//N; n0=np.bincount(i0,minlength=N)
    r=np.bincount(i0[isin_sorted(K0,ku[s+tau])],minlength=N); c=np.bincount(i0[runs[s]>=tau+1],minlength=N)
    S0=ks[s]; j0=S0//N; s0=np.bincount(j0,minlength=N); sr=np.bincount(j0[isin_sorted(S0,ks[s+tau])],minlength=N)
    retention_invariant(n0,r,c,s0,sr,tau,"start%d_tau%d"%(s,tau))
    return n0,r,c,s0,sr
def acc_new(): return {"starts":[],"peptide_starts":0,"num":0,"den":0}
def acc_add(a, num, den, sel):
    # one start: peptides with an empty initial set are missing (never 0); a start without a selected peptide adds nothing
    if sel.any():
        a["starts"].append(float(np.mean(num[sel]/den[sel]))); a["peptide_starts"]+=int(sel.sum()); a["num"]+=int(num[sel].sum()); a["den"]+=int(den[sel].sum())
def acc_out(a, n_starts, reason):
    # MAIN = per-start mean over peptides, then the equal-weight mean over valid starts; COMPANION = sum numerator / sum initial
    v=a["starts"]
    return {"main_start_equal_mean":float(np.mean(v)) if v else None,"valid_starts":len(v),"valid_peptide_starts":a["peptide_starts"],
            "coverage_peptide_start_fraction":a["peptide_starts"]/(N*n_starts),"companion_sum_numerator_over_sum_initial":(a["num"]/a["den"]) if a["den"] else None,
            "sum_numerator":a["num"],"sum_initial":a["den"],"missing_reason":None if v else reason}
MISSING={"R":"no_peptide_with_initial_partner_at_any_start","C_grid":"no_peptide_with_initial_partner_at_any_start",
         "R_shared":"no_peptide_with_initial_shared_partner_at_any_start","stratum":"no_peptide_in_this_stratum_at_any_start"}
def retention_window(ku, ks, times_ps):
    # one 300-frame window on the 1-ns grid: the starts are its first N_STARTS grid frames (main 0.5-199.5 ns, late 300.5-499.5 ns) and
    # every lag ends inside it; a decode or geometry failure has already stopped the node, so every start has a complete grid
    require(len(ku)==len(ks)==len(times_ps)==300 and all(times_ps[k]==times_ps[0]+1000.0*k for k in range(300)), "retention_window_grid_ne")
    require(N_STARTS-1+max(LAGS_NS)<=299, "lag_end_outside_window")
    runs=grid_runs(ku); t0=times_ps[0]/1000.0; out={"start_ns_first":t0,"start_ns_last":t0+N_STARTS-1,"n_starts_declared":N_STARTS,"lags":{}}
    for tau in LAGS_NS:
        acc={q:acc_new() for q in ("R","C_grid","R_shared")}; blk=[{q:acc_new() for q in acc} for _ in range(6)]; st={name:acc_new() for name,_,_ in STRATA}
        for s in range(N_STARTS):
            n0,r,c,s0,sr=retention_start(ku,ks,runs,s,tau); has=n0>0
            for a in (acc,blk[s//50]):
                acc_add(a["R"],r,n0,has); acc_add(a["C_grid"],c,n0,has); acc_add(a["R_shared"],sr,s0,s0>0)
            for name,lo,hi in STRATA: acc_add(st[name],r,n0,has&(n0>=lo)&(n0<=(N if hi is None else hi)))
        blocks=[]
        for bi in range(6):
            nb=sum(1 for s in range(N_STARTS) if s//50==bi); span={"block_index":bi,"start_ns":t0+50*bi,"end_ns":t0+50*bi+49}
            if not nb: blocks.append({**span,"status":"not_applicable","n_starts":0,"reason":"no start in this block"}); continue
            blocks.append({**span,"status":"computed","n_starts":nb,**{q:acc_out(blk[bi][q],nb,MISSING[q]) for q in acc}})
        out["lags"][str(tau)]={"tau_ns":tau,"n_starts_grid_intact":N_STARTS,"end_ns_last":t0+N_STARTS-1+tau,**{q:acc_out(acc[q],N_STARTS,MISSING[q]) for q in acc},
                               "R_by_initial_partner_count":{name:dict(acc_out(st[name],N_STARTS,MISSING["stratum"]),bin=[lo,hi]) for name,lo,hi in STRATA},
                               "blocks":blocks}
    return out
def regression_gates(b, layers, ea):
    # note §5; per run, both windows; mismatching fields are listed by name only (no values)
    X=b["refs"]; out={}
    def gate(name, mism, n): out[name]={"pass":not mism,"n_compared":n,"n_mismatch":len(mism),"first_mismatch":mism[:8]}
    tab=[]
    for w in ("main","late"):
        rm=layers[w]["run_mean"]
        mine={"A":rm["residue_contact_degree_all_peptides"],"EA_degree":ea[w],"O":rm["O_mean_covered_peptides"],"d":rm["distance_mean_nm"]}
        tab+=[w+":"+k for k in sorted(mine) if (None if mine[k] is None else "%.6f"%mine[k])!=X["ref_table"][w][k]]
    gate("run_endpoints_eq_full_table_6dp",tab,8)
    gate("EA_degree_eq_crosslayer_2EA_over_N_6dp",[w for w in ("main","late") if "%.6f"%ea[w]!=X["ref_xlayer_EA"][w]],2)
    out["internal_kernel_partner_sets_and_retention_invariant"]={"pass":True,"n_compared":600,"n_mismatch":0,"first_mismatch":[],
        "rule":"checked while computing: in every frame the partner sets == the frozen kernel's residue-pair count / peptide-pair count / union "
               "degree / covered peptides / O (exact) with symmetric molecule-index ids; in every (peptide, start, lag) record 0 <= C_grid <= R <= 1, "
               "C_grid == R at tau 1, 0 <= R_shared <= 1; a failure stops before this record"}
    return out

def summarize(rows):
    out=aggregate(rows); out["concentration_frame_mean_mM"]=float(np.mean([r["concentration_mM"] for r in rows])); return out
def decode_and_compute(xtc_path, expected, natoms_expected, select, site_counts, gro_xyz, n_solute, n_molecules=None, retention=False):
    # retention (partner-retention read): per-frame partner keys from the frozen kernel's contact test (checked against the kernel in
    # every frame), then the lagged retention of each window; False = the sibling's low read only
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
    kus=[]; kss=[]; eas=[]; tk=tr=0.0
    require(stable(xtc.stat())==stable(before),"xtc_changed_before_decode")
    with XTCFile(str(xtc),"r") as xdr:
      for frame in frames:
        xdr._bytes_seek(frame["byte_offset"]); data=xdr.read()
        require(data.step==frame["step"] and data.time==frame["time_ps"] and data.x.shape==(natoms_expected,3) and np.isfinite(data.x).all(), "decoded_frame_identity_ne")
        box=np.asarray(data.box,dtype=float); require(np.array_equal(box,np.array(frame["box"]).reshape(3,3)), "decoded_box_ne_header")
        lengths=np.diag(box); require(np.max(np.abs(box-np.diag(lengths)))<1e-12 and (lengths>1.2).all(), "box_not_orthorhombic")
        coords=np.asarray(data.x[select],dtype=float)
        t_=time.monotonic(); result=compute_sites_frame(coords,lengths,N,site_counts,0.600); tk+=time.monotonic()-t_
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
            if retention:   # the same decoded frame and kernel result: partner keys (kept in memory, never emitted)
                t_=time.monotonic(); ku,ks,nA=partner_keys_frame(coords,lengths,site_counts,result); tr+=time.monotonic()-t_
                kus.append(ku); kss.append(ks); eas.append(2*nA/N)
    require(stable(xtc.stat())==stable(before),"xtc_changed_during_sparse_decode")
    require(len(rows)==600 and [r["logical_time_ps"] for r in rows]==list(range(500,600000,1000)), "output_grid_ne")
    layers={}
    for layer,start in (("main",0),("late",300)):
        r=rows[start:start+300]
        layers[layer]={"start_ns":r[0]["logical_time_ps"]/1000,"end_ns":r[-1]["logical_time_ps"]/1000,"run_mean":summarize(r),
                       "blocks":[{"block_index":b,"start_ns":r[b*50]["logical_time_ps"]/1000,"end_ns":r[b*50+49]["logical_time_ps"]/1000,**summarize(r[b*50:(b+1)*50])} for b in range(6)]}
    x=None
    if retention:
        require(len(kus)==600 and len(kss)==600 and len(eas)==600, "retention_grid_ne")
        t_=time.monotonic(); ret,ea={},{}
        for layer,start in (("main",0),("late",300)):
            ret[layer]=retention_window(kus[start:start+300],kss[start:start+300],[r["logical_time_ps"] for r in rows[start:start+300]])
            ea[layer]=float(np.mean(eas[start:start+300]))
        x={"retention":ret,"EA_degree":ea,"timing":{"site_kernel_s":tk,"partner_sets_s":tr,"retention_s":time.monotonic()-t_}}
    return scan, layers, qc, header_hash.hexdigest(), row_hash.hexdigest(), x

runtime={"python":sys.version.split()[0],"numpy":np.__version__,"scipy":scipy.__version__,"MDAnalysis":MDAnalysis.__version__}
host=socket.gethostname(); boot=boot_id(); niceness=current_niceness(); ionice_path=shutil.which("ionice")

emit({"event":"READOUT_START","utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"node":NODE,"host":host,"boot_id":boot,"scope":SCOPE,
      "runtime":runtime,"scanner_sha256":SCANNER_SHA,"kernel_sha256":KERNEL_SHA,"declaration_sha256":DECLARATION_SHA,
      "definitions_declaration_sha256":DEFINITIONS_DECLARATION_SHA,"candidate_sha256":CANDIDATE_SHA,"definitions":DEFINITIONS,"n_planned_runs":len(BINDINGS),
      "niceness":niceness,"ionice_path":ionice_path,"lags_ns":list(LAGS_NS),"n_starts":N_STARTS})
completed=0
try:
 require(host==HOST, "hostname_ne")
 require(type(niceness) is int and niceness>=19, "not_low_priority_niceness:%s"%(niceness,))   # note §5 (30c): A/Z MD has priority
 # one-shot node: bind EVERY run first (receipt; ITP/TPR/GRO by sha256; XTC lstat + 56-byte header) so a binding failure stops
 # before any decode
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
    scan,layers,qc,hid,rid,x=decode_and_compute(ident["xtc"]["path"],ident["xtc"],info["natoms"],select,tuple(info["site_counts"]),gro_xyz,info["n_solute"],
                                               info["n_molecules_actual_gro"],retention=True)
    t_dec=time.monotonic()-t0; t1=time.monotonic()
    gates=regression_gates(b,layers,x["EA_degree"]); t_gate=time.monotonic()-t1
    failed={k:{"n_compared":v["n_compared"],"n_mismatch":v["n_mismatch"],"first_mismatch":v["first_mismatch"]} for k,v in gates.items() if not v["pass"]}
    if failed: raise RuntimeError("regression_gate_failed:"+b["run"]+":"+b["arm"]+":"+json.dumps(failed,sort_keys=True,separators=(",",":")))
    timing={"bind_wall_seconds":bind_wall,"bind_cpu_seconds":bind_cpu,"decode_and_compute_wall_seconds":t_dec,"site_kernel_seconds":x["timing"]["site_kernel_s"],
            "partner_sets_seconds":x["timing"]["partner_sets_s"],"retention_seconds":x["timing"]["retention_s"],"gates_wall_seconds":t_gate,
            "run_cpu_seconds":bind_cpu+time.process_time()-cpu,"run_wall_seconds":bind_wall+time.monotonic()-t0}
    result={"run":b["run"],"run_id":b["run_id"],"sequence":b["sequence"],"replicate":b["replicate"],"arm":b["arm"],"half":b["half"],"model":MODEL_LABEL,
            "status":"EXPLORATORY_MATCHED_GRID_READOUT_PASS_NOT_FORMAL_SCIENCE_AUTH","source_identity":ident,
            "xtc_scan":{k:scan[k] for k in ("file_sha256","frames","natoms","header_grid_digest")},**info,
            "selected_time_grid":{"first_ps":500,"last_ps":599500,"stride_ps":1000,"n_analysis_frames":600,"n_qc_frames":1},
            "frame_identity_digest":hid,"frame_result_digest":rid,"layers":layers,"final_xtc_vs_GRO_qc":qc,
            "partner_retention":x["retention"],"aromatic_partner_degree_2EA_over_N":x["EA_degree"],"regression_gates":gates,"timing":timing,
            "cpu_seconds":timing["run_cpu_seconds"],"wall_seconds":timing["run_wall_seconds"]}
    completed+=1; emit({"event":"RUN_READOUT_COMPLETE","result":result,"completed":completed})
 emit({"event":"ALL_COMPLETE","n_runs":completed,"wall_seconds":time.monotonic()-started,"utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"no_MD":True,"remote_writes":0})
except Exception as exc:
 emit({"event":"READOUT_STOP_NOT_PRODUCTION_FAILURE","completed":completed,"error":type(exc).__name__+":"+str(exc),"wall_seconds":time.monotonic()-started})

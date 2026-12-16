import hashlib,json
NODE='bj1'
HOST='<node-host>'
MODEL='M3'
MODEL_LABEL='adapted-M3'
N=1200
SITE_TABLE={'PHE': ['SC1', 'SC2', 'SC3'], 'TYR': ['SC1', 'SC2', 'SC3', 'SC4'], 'TRP': ['SC1', 'SC2', 'SC3', 'SC4', 'SC5']}
AA3={'A': 'ALA', 'C': 'CYS', 'D': 'ASP', 'E': 'GLU', 'F': 'PHE', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'K': 'LYS', 'L': 'LEU', 'M': 'MET', 'N': 'ASN', 'P': 'PRO', 'Q': 'GLN', 'R': 'ARG', 'S': 'SER', 'T': 'THR', 'V': 'VAL', 'W': 'TRP', 'Y': 'TYR'}
ROOT='<node>/second_paper_scfix_dihedral_off_v0_2'
PACKAGE_MANIFEST_SHA='d71e3400d2780b31a1fd008a67906e91249a2cfd053f7fb7ebf3cf9fa4ff179e'
LAUNCH_MANIFEST_SHA='afbc0e9a714fbb45dc05bcce8004b9e8ad4d89c8a0d3d3ed2f21b79705db6533'
LAUNCH_PY_SHA='f6b10ce2f1670cd7d8d4db8db5be79792b879d0c2f0f744ee266e29e30bdf999'
OFF_CANDIDATE_SHA='e4259dc6bb0bc1239a2ac0c34e54c4f4057e24243e88312ba9ce0dc915d58226'
BUILD_RECEIPT_SHA='ba8471376741d5451668a711626b42a7453dd863d7cc200b69bb9e819a434b12'
TERMINAL_SHA='847d9c7bd6555ce66a708b85d99a7291d545d2ee115d24142555fdba76dbf54f'
BUILD_STATUS='OFF_BUILD_PASS_NOT_MD_AUTH'
ORDER=['KFF_saz1_OFF', 'FKF_saz1_OFF', 'FFK_saz1_OFF', 'KFF_saz2_OFF', 'FKF_saz2_OFF', 'FFK_saz2_OFF', 'KFF_saz3_OFF', 'FKF_saz3_OFF', 'FFK_saz3_OFF']
PASS_STATUS='OFF_RUN_TECHNICAL_PASS_350NS_NOT_FORMAL_600NS'
TERMINAL_STATUSES=['OFF_LAUNCH_COMPLETE_9_OF_9', 'OFF_LAUNCH_STOP_NO_RETRY']
CLAIM_SCHEMA='second-paper-scfix-off-launch-claim-v0.1'
TERMINAL_SCHEMA='second-paper-scfix-off-launch-terminal-v0.1'
EXPECTED_OUTPUTS=['md.cpt', 'md.edr', 'md.gro', 'md.log', 'md.xtc']
SCOPE='BJ1_M3_scFix_OFF_KFF_FKF_FFK_saz1_saz3_350ns'
BINDINGS=[{'run': 'KFF_saz1_OFF', 'sequence': 'KFF', 'arm': 'OFF', 'replicate': 'saz1', 'common_id': 'KFF_saz1', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz1_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz1_OFF/PEP_0.itp', 'sha256': '08beb5af2d1ee31fb37f127f8dbad8f8e7115e16cf5d358837cf64993229727f', 'package_relpath': 'itp/KFF_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz1_OFF/md.tpr', 'sha256': 'e6519ac53c0d67def58ff413a50a8fb094a9c2d6377a5fc20eef8a86dc5cf054', 'size': 1548052}, 'site_counts': [3, 3]}, {'run': 'FKF_saz1_OFF', 'sequence': 'FKF', 'arm': 'OFF', 'replicate': 'saz1', 'common_id': 'FKF_saz1', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz1_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz1_OFF/PEP_0.itp', 'sha256': '04c6160feb162ba5e3125dc34735838625dad63d52ce56211db42486b3ec9512', 'package_relpath': 'itp/FKF_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz1_OFF/md.tpr', 'sha256': '4a6cdb64de8e259441a7ea24bcafaafbee21b64e9ead0f0584715afff89e24d5', 'size': 1528800}, 'site_counts': [3, 3]}, {'run': 'FFK_saz1_OFF', 'sequence': 'FFK', 'arm': 'OFF', 'replicate': 'saz1', 'common_id': 'FFK_saz1', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz1_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz1_OFF/PEP_0.itp', 'sha256': '4bc69e85b2767e17931b96cd6cfe4952a9a9819ffbbad4daed8536fb77113647', 'package_relpath': 'itp/FFK_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz1_OFF/md.tpr', 'sha256': 'ddcd1b35a03fd19a4667ac9d90076f3c6f95c39125026551835ed5a6585fc608', 'size': 1533628}, 'site_counts': [3, 3]}, {'run': 'KFF_saz2_OFF', 'sequence': 'KFF', 'arm': 'OFF', 'replicate': 'saz2', 'common_id': 'KFF_saz2', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz2_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz2_OFF/PEP_0.itp', 'sha256': '08beb5af2d1ee31fb37f127f8dbad8f8e7115e16cf5d358837cf64993229727f', 'package_relpath': 'itp/KFF_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz2_OFF/md.tpr', 'sha256': 'b44116773ba9193bce059bbee30761a72f83b5d555f81d1e086616a6f94b111e', 'size': 1548200}, 'site_counts': [3, 3]}, {'run': 'FKF_saz2_OFF', 'sequence': 'FKF', 'arm': 'OFF', 'replicate': 'saz2', 'common_id': 'FKF_saz2', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz2_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz2_OFF/PEP_0.itp', 'sha256': '04c6160feb162ba5e3125dc34735838625dad63d52ce56211db42486b3ec9512', 'package_relpath': 'itp/FKF_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz2_OFF/md.tpr', 'sha256': 'e856cac6a242c79811e48683e0f67443b50a8333a4db27b7681e92b63eb5c4f2', 'size': 1527400}, 'site_counts': [3, 3]}, {'run': 'FFK_saz2_OFF', 'sequence': 'FFK', 'arm': 'OFF', 'replicate': 'saz2', 'common_id': 'FFK_saz2', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz2_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz2_OFF/PEP_0.itp', 'sha256': '4bc69e85b2767e17931b96cd6cfe4952a9a9819ffbbad4daed8536fb77113647', 'package_relpath': 'itp/FFK_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz2_OFF/md.tpr', 'sha256': '093df66e69e3bc2d36ddadd4c16e07b1b05d0dee64c623a770e3623878f84685', 'size': 1533252}, 'site_counts': [3, 3]}, {'run': 'KFF_saz3_OFF', 'sequence': 'KFF', 'arm': 'OFF', 'replicate': 'saz3', 'common_id': 'KFF_saz3', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz3_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz3_OFF/PEP_0.itp', 'sha256': '08beb5af2d1ee31fb37f127f8dbad8f8e7115e16cf5d358837cf64993229727f', 'package_relpath': 'itp/KFF_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/KFF_saz3_OFF/md.tpr', 'sha256': '2178914a2b59abc51875b4ecb2585cec3ea2c12f8bc9ecb47b6e929e411a8d9d', 'size': 1548552}, 'site_counts': [3, 3]}, {'run': 'FKF_saz3_OFF', 'sequence': 'FKF', 'arm': 'OFF', 'replicate': 'saz3', 'common_id': 'FKF_saz3', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz3_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz3_OFF/PEP_0.itp', 'sha256': '04c6160feb162ba5e3125dc34735838625dad63d52ce56211db42486b3ec9512', 'package_relpath': 'itp/FKF_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FKF_saz3_OFF/md.tpr', 'sha256': '36d69cfff9e01e1f118751f3c4f9dff527c9a3ba17c4b3d65628d7d59c33d6f2', 'size': 1527100}, 'site_counts': [3, 3]}, {'run': 'FFK_saz3_OFF', 'sequence': 'FFK', 'arm': 'OFF', 'replicate': 'saz3', 'common_id': 'FFK_saz3', 'dir': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz3_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz3_OFF/PEP_0.itp', 'sha256': '4bc69e85b2767e17931b96cd6cfe4952a9a9819ffbbad4daed8536fb77113647', 'package_relpath': 'itp/FFK_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_v0_2/runs/FFK_saz3_OFF/md.tpr', 'sha256': '55f834de00bbf10d23b7adf16cafe76d5b48e8c08b2eac6a88e94efc1cba553a', 'size': 1534500}, 'site_counts': [3, 3]}]
BS_KERNEL_SOURCE='"""Small exploratory compact-tripeptide geometry decomposition, never causality.\n\nR is the two-PHE unweighted ring-center displacement. B joins their own BB\nattachment beads along one unwrapped three-BB backbone; S is the difference of\nthe two BB-to-ring-center vectors. R = B + S, so R^2 = B^2 + S^2 + 2 B dot S.\nThe cross term may be negative. No contact/energy/statistical gate is defined.\n"""\nfrom __future__ import annotations\n\nimport numpy as np\n\nMETRICS = ("mean_R2_nm2", "mean_B2_nm2", "mean_S2_nm2",\n           "mean_cross_2BdotS_nm2", "mean_R_nm", "mean_B_nm")\nDEFINITION = {\n    "scope": "exploratory KFF/FKF/FFK M2.1 B1, nine runs, main 0.5..299.5ns",\n    "B": "second PHE BB minus first PHE BB, using sequential three-BB unwrapping",\n    "S": "(ring_center2-BB2) - (ring_center1-BB1)",\n    "R": "ring_center2-ring_center1 = B+S",\n    "identity": "per molecule R^2=B^2+S^2+2BdotS, absolute tolerance 1e-12 nm^2",\n    "ring_center": "unweighted three-SC geometric center; not center of mass",\n    "PBC": "orthorhombic compact tripeptide only, actual BB chain and BB-SC1/ring paths",\n    "guards": "unique MIC; BB bond <1nm; BB-SC1 <1.5nm; ring diameter <1nm; R<3nm; all tested displacements <box/4",\n    "aggregation": "all 1200 molecules per frame, equal 300 frames per run, six 50-frame blocks; no frame-IID inference",\n    "interpretation": "additive decomposition of mean squared separation; not causal or energetic shares; do not square mean distances",\n    "no": "no MD, B2 data, fitting, contact threshold changes, production changes or timer action",\n}\n\n\ndef require(condition, message):\n    if not condition:\n        raise RuntimeError(message)\n\n\ndef template_indices(residue_indices, residue_names, bead_names, sequence):\n    """Validate one actual ordered 11-bead template, returning BB/ring indices."""\n    residues = np.asarray(residue_indices)\n    rnames = np.asarray(residue_names)\n    names = np.asarray(bead_names)\n    require(sequence in ("KFF", "FKF", "FFK") and residues.shape == rnames.shape == names.shape == (11,),\n            "template_scope_or_shape_ne")\n    bb, rings, phe_positions = [], [], []\n    expected = {"K": ("LYS", ["BB", "SC1", "SC2"]),\n                "F": ("PHE", ["BB", "SC1", "SC2", "SC3"])}\n    require(np.array_equal(np.unique(residues), [1, 2, 3]), "template_residue_numbers_ne")\n    for pos, aa in enumerate(sequence, start=1):\n        ids = np.flatnonzero(residues == pos)\n        rn, bn = expected[aa]\n        require((rnames[ids] == rn).all() and names[ids].tolist() == bn,\n                "template_ordered_residue_beads_ne")\n        bb.append(int(ids[0]))\n        if aa == "F":\n            rings.append(ids[1:].tolist())\n            phe_positions.append(pos-1)\n    require(np.array_equal(np.sort(bb + [i for ring in rings for i in ring]),\n                          np.sort(np.flatnonzero((names == "BB") | (rnames == "PHE")))),\n            "template_selection_ne")\n    return {"bb_indices": bb, "ring_indices": rings, "phe_backbone_positions": phe_positions}\n\n\ndef _mic(delta, box):\n    displacement = np.asarray(delta, dtype=float)\n    wrapped = displacement - box * np.round(displacement / box)\n    require(not np.isclose(np.abs(wrapped), box/2, rtol=0, atol=1e-12).any(),\n            "mic_half_box_ambiguous")\n    return wrapped\n\n\ndef _small(delta, box, name):\n    require((np.abs(delta) < box/4).all(), name + "_not_small_relative_to_box")\n\n\ndef compute_vectors(xyz_nm, box_nm, mapping):\n    """Return vectors for tests/diagnostics; production readout stores only means."""\n    xyz, box = np.asarray(xyz_nm, dtype=float), np.asarray(box_nm, dtype=float)\n    require(xyz.ndim == 3 and xyz.shape[1:] == (11, 3) and len(xyz) > 0\n            and np.isfinite(xyz).all(), "coordinate_shape_or_finite_ne")\n    require(box.shape == (3,) and np.isfinite(box).all() and (box > 6).all(),\n            "orthorhombic_box_lengths_invalid")\n    bb_ids, ring_ids = mapping["bb_indices"], mapping["ring_indices"]\n    phe_pos = mapping["phe_backbone_positions"]\n    require(len(bb_ids) == 3 and np.shape(ring_ids) == (2, 3)\n            and len(phe_pos) == 2 and phe_pos[0] < phe_pos[1]\n            and set(phe_pos).issubset({0, 1, 2}), "mapping_invalid")\n    backbone = np.zeros((len(xyz), 3, 3), dtype=float)\n    for j in (1, 2):\n        step = _mic(xyz[:, bb_ids[j]]-xyz[:, bb_ids[j-1]], box)\n        require((np.linalg.norm(step, axis=1) < 1).all(), "backbone_step_ge_1nm")\n        _small(step, box, "backbone_step")\n        backbone[:, j] = backbone[:, j-1] + step\n    centers = []\n    for slot in (0, 1):\n        ids, pos = ring_ids[slot], phe_pos[slot]\n        root = _mic(xyz[:, ids[0]] - xyz[:, bb_ids[pos]], box)\n        require((np.linalg.norm(root, axis=1) < 1.5).all(), "BB_SC1_distance_ge_1p5nm")\n        _small(root, box, "BB_SC1")\n        local = _mic(xyz[:, ids] - xyz[:, ids[0], None, :], box)\n        pair_delta = local[:, :, None, :] - local[:, None, :, :]\n        require((np.linalg.norm(pair_delta, axis=-1).max(axis=(1, 2)) < 1).all(),\n                "ring_diameter_ge_1nm")\n        _small(pair_delta, box, "ring")\n        centers.append(backbone[:, pos] + root + local.mean(axis=1))\n    first, second = centers\n    B = backbone[:, phe_pos[1]]-backbone[:, phe_pos[0]]\n    S = (second-backbone[:, phe_pos[1]])-(first-backbone[:, phe_pos[0]])\n    R = second-first\n    require((np.linalg.norm(R, axis=1) < 3).all(), "ring_center_distance_ge_3nm")\n    _small(B, box, "BB_pair")\n    _small(S, box, "relative_sidechain")\n    _small(R, box, "ring_center_pair")\n    require(np.max(np.abs(R-B-S)) <= 1e-12, "vector_identity_ne")\n    return R, B, S\n\n\ndef compute_frame(xyz_nm, box_nm, mapping):\n    R, B, S = compute_vectors(xyz_nm, box_nm, mapping)\n    r2, b2, s2 = (np.einsum("ij,ij->i", v, v) for v in (R, B, S))\n    cross = 2*np.einsum("ij,ij->i", B, S)\n    residual = float(np.max(np.abs(r2-b2-s2-cross)))\n    require(residual <= 1e-12, "squared_identity_ne")\n    return {"n_molecules": len(R), "mean_R2_nm2": float(np.mean(r2)),\n            "mean_B2_nm2": float(np.mean(b2)), "mean_S2_nm2": float(np.mean(s2)),\n            "mean_cross_2BdotS_nm2": float(np.mean(cross)),\n            "mean_R_nm": float(np.mean(np.sqrt(r2))), "mean_B_nm": float(np.mean(np.sqrt(b2))),\n            "max_identity_residual_nm2": residual}\n\n\ndef aggregate(rows):\n    require(bool(rows) and len({r["n_molecules"] for r in rows}) == 1, "aggregate_shape_ne")\n    out = {key: float(np.mean([r[key] for r in rows])) for key in METRICS}\n    out.update(n_frames=len(rows), n_molecules=rows[0]["n_molecules"],\n               molecule_frame_observations=len(rows)*rows[0]["n_molecules"],\n               max_identity_residual_nm2=max(r["max_identity_residual_nm2"] for r in rows))\n    require(abs(out["mean_R2_nm2"]-out["mean_B2_nm2"]-out["mean_S2_nm2"]\n                -out["mean_cross_2BdotS_nm2"]) <= 1e-12, "aggregate_identity_ne")\n    return out\n'
XTC_FRAMES=17501
STEP_DELTA=1000
TIME_DELTA_PS=20.0
LAST_STEP=17500000
LAST_PS=350000.0
WANTED=[25, 75, 125, 175, 225, 275, 325, 375, 425, 475, 525, 575, 625, 675, 725, 775, 825, 875, 925, 975, 1025, 1075, 1125, 1175, 1225, 1275, 1325, 1375, 1425, 1475, 1525, 1575, 1625, 1675, 1725, 1775, 1825, 1875, 1925, 1975, 2025, 2075, 2125, 2175, 2225, 2275, 2325, 2375, 2425, 2475, 2525, 2575, 2625, 2675, 2725, 2775, 2825, 2875, 2925, 2975, 3025, 3075, 3125, 3175, 3225, 3275, 3325, 3375, 3425, 3475, 3525, 3575, 3625, 3675, 3725, 3775, 3825, 3875, 3925, 3975, 4025, 4075, 4125, 4175, 4225, 4275, 4325, 4375, 4425, 4475, 4525, 4575, 4625, 4675, 4725, 4775, 4825, 4875, 4925, 4975, 5025, 5075, 5125, 5175, 5225, 5275, 5325, 5375, 5425, 5475, 5525, 5575, 5625, 5675, 5725, 5775, 5825, 5875, 5925, 5975, 6025, 6075, 6125, 6175, 6225, 6275, 6325, 6375, 6425, 6475, 6525, 6575, 6625, 6675, 6725, 6775, 6825, 6875, 6925, 6975, 7025, 7075, 7125, 7175, 7225, 7275, 7325, 7375, 7425, 7475, 7525, 7575, 7625, 7675, 7725, 7775, 7825, 7875, 7925, 7975, 8025, 8075, 8125, 8175, 8225, 8275, 8325, 8375, 8425, 8475, 8525, 8575, 8625, 8675, 8725, 8775, 8825, 8875, 8925, 8975, 9025, 9075, 9125, 9175, 9225, 9275, 9325, 9375, 9425, 9475, 9525, 9575, 9625, 9675, 9725, 9775, 9825, 9875, 9925, 9975, 10025, 10075, 10125, 10175, 10225, 10275, 10325, 10375, 10425, 10475, 10525, 10575, 10625, 10675, 10725, 10775, 10825, 10875, 10925, 10975, 11025, 11075, 11125, 11175, 11225, 11275, 11325, 11375, 11425, 11475, 11525, 11575, 11625, 11675, 11725, 11775, 11825, 11875, 11925, 11975, 12025, 12075, 12125, 12175, 12225, 12275, 12325, 12375, 12425, 12475, 12525, 12575, 12625, 12675, 12725, 12775, 12825, 12875, 12925, 12975, 13025, 13075, 13125, 13175, 13225, 13275, 13325, 13375, 13425, 13475, 13525, 13575, 13625, 13675, 13725, 13775, 13825, 13875, 13925, 13975, 14025, 14075, 14125, 14175, 14225, 14275, 14325, 14375, 14425, 14475, 14525, 14575, 14625, 14675, 14725, 14775, 14825, 14875, 14925, 14975, 15025, 15075, 15125, 15175, 15225, 15275, 15325, 15375, 15425, 15475, 15525, 15575, 15625, 15675, 15725, 15775, 15825, 15875, 15925, 15975, 16025, 16075, 16125, 16175, 16225, 16275, 16325, 16375, 16425, 16475, 16525, 16575, 16625, 16675, 16725, 16775, 16825, 16875, 16925, 16975, 17025, 17075, 17125, 17175, 17225, 17275, 17325, 17375, 17425, 17475, 17500]
QC_FRAME=17500
WINDOW_SLICES={'primary': [50, 350], 'companion': [0, 300]}
WINDOW_NS={'primary': [50.5, 349.5], 'companion': [0.5, 299.5]}
BS_TOL_NM=1e-12
SCAN_SOURCE='"""Strict physical XTC time-grid evidence shared by M3 smoke and production.\n\nThe public producer is path-only.  It runs exactly ``gmx check -f <xtc>`` and\nindependently scans every XTC/XDR frame header from the bound physical file.\nGROMACS progress output is deliberately treated as a sparse progress display,\nnot as a complete frame list.  Complete-grid authority comes from the XTC\nheaders, while the fixed ``gmx check`` transcript must independently report the\nsame frame count, cadence, atom count, first frame, and last frame.\n\nNo trajectory coordinates are decoded, no third-party package is imported, and\nthis module never opens an output file.\n"""\nfrom __future__ import annotations\n\nimport hashlib\nimport io\nimport json\nimport math\nimport os\nimport re\nimport stat\nimport struct\nimport subprocess\n\n\nEVIDENCE_SCHEMA = "adapted-m3-physical-xtc-grid-evidence-v0.1"\nSCAN_SCHEMA = "adapted-m3-streaming-xtc-xdr-header-scan-v0.1"\nCHECK_SCHEMA = "adapted-m3-gmx-check-structured-transcript-v0.1"\nXTC_MAGIC = 1995\n_SHA_RE = re.compile(r"^[0-9a-f]{64}$")\n_NUMBER = r"[-+]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[Ee][-+]?\\d+)?"\n_READING_RE = re.compile(\n    r"Reading\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_LAST_RE = re.compile(r"Last\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_ATOM_RE = re.compile(r"(?m)^\\s*#\\s*Atoms\\s+(\\d+)\\s*$")\n_SUMMARY_RE = re.compile(\n    r"(?m)^\\s*(Step|Time|Coords|Box)\\s+(\\d+)\\s+(%s)\\s*$" % _NUMBER)\n\n\nclass XtcPhysicalGridError(Exception):\n    """Fail-closed refusal in physical XTC grid validation."""\n\n\ndef _require(condition, reason):\n    if not condition:\n        raise XtcPhysicalGridError(reason)\n\n\ndef _sha(raw):\n    return hashlib.sha256(bytes(raw)).hexdigest()\n\n\ndef _canonical(value):\n    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,\n                      allow_nan=False).encode("utf-8")\n\n\ndef _is_sha(value):\n    return isinstance(value, str) and _SHA_RE.fullmatch(value) is not None\n\n\ndef _exact_int(value, where, *, positive=False):\n    _require(type(value) is int, "%s_not_int" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return value\n\n\ndef _finite_number(value, where, *, positive=False):\n    _require(type(value) in (int, float) and math.isfinite(value), "%s_not_finite" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return float(value)\n\n\nclass _HashedReader:\n    def __init__(self, stream, size):\n        self.stream = stream\n        self.size = size\n        self.offset = 0\n        self.hasher = hashlib.sha256()\n\n    def read_exact(self, count, where):\n        _require(type(count) is int and count >= 0, "xtc_read_count_invalid:%s" % where)\n        _require(self.offset + count <= self.size, "xtc_payload_past_eof:%s" % where)\n        chunks, remaining = [], count\n        while remaining:\n            chunk = self.stream.read(min(remaining, 1024 * 1024))\n            _require(isinstance(chunk, (bytes, bytearray)) and chunk,\n                     "xtc_short_read:%s" % where)\n            chunks.append(bytes(chunk))\n            self.hasher.update(chunk)\n            self.offset += len(chunk)\n            remaining -= len(chunk)\n        return b"".join(chunks)\n\n    def read_magic_or_eof(self):\n        if self.offset == self.size:\n            return None\n        return self.read_exact(4, "magic")\n\n\ndef _scan_stream(stream, size, *, expected_size, expected_sha256, expected_frames,\n                 expected_step_delta, expected_time_delta_ps):\n    """Private pure core used by both path validation and deterministic tests."""\n    _exact_int(size, "xtc_size")\n    _exact_int(expected_size, "expected_xtc_size", positive=True)\n    _require(size == expected_size, "xtc_size_ne_expected")\n    _require(_is_sha(expected_sha256), "expected_xtc_sha256_invalid")\n    _exact_int(expected_frames, "expected_frames", positive=True)\n    _exact_int(expected_step_delta, "expected_step_delta", positive=True)\n    cadence = _finite_number(expected_time_delta_ps, "expected_time_delta_ps", positive=True)\n\n    reader = _HashedReader(stream, size)\n    frame_index = 0\n    natoms_fixed = None\n    first_step = first_time = last_step = last_time = None\n    grid_hasher = hashlib.sha256()\n    while True:\n        magic_raw = reader.read_magic_or_eof()\n        if magic_raw is None:\n            break\n        magic = struct.unpack(">i", magic_raw)[0]\n        _require(magic == XTC_MAGIC, "xtc_magic_ne_1995:%d" % frame_index)\n        natoms = struct.unpack(">i", reader.read_exact(4, "natoms"))[0]\n        step = struct.unpack(">i", reader.read_exact(4, "step"))[0]\n        time_ps = struct.unpack(">f", reader.read_exact(4, "time"))[0]\n        box = struct.unpack(">9f", reader.read_exact(36, "box"))\n        _require(natoms > 0, "xtc_natoms_not_positive:%d" % frame_index)\n        if natoms_fixed is None:\n            natoms_fixed = natoms\n        _require(natoms == natoms_fixed, "xtc_natoms_drift:%d" % frame_index)\n        _require(math.isfinite(time_ps), "xtc_time_not_finite:%d" % frame_index)\n        _require(all(math.isfinite(value) for value in box),\n                 "xtc_box_not_finite:%d" % frame_index)\n        expected_step = frame_index * expected_step_delta\n        expected_time = frame_index * cadence\n        _require(step == expected_step, "xtc_step_grid_ne_expected:%d:%d/%d" %\n                 (frame_index, step, expected_step))\n        _require(time_ps == expected_time, "xtc_time_grid_ne_expected:%d:%.9g/%.9g" %\n                 (frame_index, time_ps, expected_time))\n\n        coordinate_count = struct.unpack(">i", reader.read_exact(4, "coordinate_count"))[0]\n        _require(coordinate_count == natoms,\n                 "xtc_coordinate_count_ne_natoms:%d" % frame_index)\n        if coordinate_count <= 9:\n            coords = struct.unpack(">%df" % (3 * coordinate_count),\n                                   reader.read_exact(12 * coordinate_count, "coordinates"))\n            _require(all(math.isfinite(value) for value in coords),\n                     "xtc_coordinate_not_finite:%d" % frame_index)\n        else:\n            precision = struct.unpack(">f", reader.read_exact(4, "precision"))[0]\n            _require(math.isfinite(precision) and precision > 0,\n                     "xtc_precision_not_finite_positive:%d" % frame_index)\n            reader.read_exact(24, "minmax_ints")\n            smallidx = struct.unpack(">i", reader.read_exact(4, "smallidx"))[0]\n            _require(smallidx >= 0, "xtc_smallidx_negative:%d" % frame_index)\n            compressed_size = struct.unpack(">i", reader.read_exact(4, "compressed_size"))[0]\n            _require(compressed_size > 0, "xtc_compressed_size_not_positive:%d" % frame_index)\n            padded = (compressed_size + 3) & ~3\n            reader.read_exact(padded, "compressed_payload")\n\n        if frame_index == 0:\n            first_step, first_time = step, time_ps\n        last_step, last_time = step, time_ps\n        grid_hasher.update(struct.pack(">qii f", frame_index, natoms, step, time_ps))\n        frame_index += 1\n\n    _require(reader.offset == size, "xtc_scan_end_offset_ne_file_size")\n    _require(frame_index == expected_frames,\n             "xtc_frame_count_ne_expected:%d/%d" % (frame_index, expected_frames))\n    observed_sha = reader.hasher.hexdigest()\n    _require(observed_sha == expected_sha256, "xtc_sha256_ne_expected")\n    return {"schema": SCAN_SCHEMA, "file_size": size, "file_sha256": observed_sha,\n            "frames": frame_index, "natoms": natoms_fixed,\n            "first_step": first_step, "last_step": last_step,\n            "first_time_ps": first_time, "last_time_ps": last_time,\n            "step_delta": expected_step_delta, "time_delta_ps": cadence,\n            "end_offset": reader.offset, "header_grid_digest": grid_hasher.hexdigest()}\n\n\ndef _scan_bytes(raw, **expected):\n    _require(isinstance(raw, (bytes, bytearray)), "xtc_bytes_not_bytes")\n    return _scan_stream(io.BytesIO(bytes(raw)), len(raw), **expected)\n\n\ndef _parse_check_text(text, scan, *, expected_frames, expected_time_delta_ps):\n    _require(isinstance(text, str) and text, "gmx_check_text_empty")\n    normalized = text.replace("\\r", "\\n")\n    readings = [(int(index), float(time_ps)) for index, time_ps in _READING_RE.findall(normalized)]\n    _require(readings, "gmx_check_reading_rows_empty")\n    _require(readings[0] == (0, 0.0), "gmx_check_first_reading_ne_zero")\n    _require(all(b[0] > a[0] for a, b in zip(readings, readings[1:])),\n             "gmx_check_reading_frames_not_strict_increasing")\n    cadence = float(expected_time_delta_ps)\n    for index, time_ps in readings:\n        _require(index < expected_frames and time_ps == index * cadence,\n                 "gmx_check_progress_row_ne_grid:%d" % index)\n    _require(readings[-1] == (expected_frames - 1, (expected_frames - 1) * cadence),\n             "gmx_check_last_reading_ne_expected")\n\n    last_rows = [(int(index), float(time_ps)) for index, time_ps in _LAST_RE.findall(normalized)]\n    _require(len(last_rows) == 1, "gmx_check_last_frame_ne_exactly_one")\n    _require(last_rows[0] == readings[-1], "gmx_check_last_frame_ne_last_reading")\n    atom_rows = [int(value) for value in _ATOM_RE.findall(normalized)]\n    _require(atom_rows == [scan["natoms"]], "gmx_check_atom_count_ne_scan")\n\n    summary = {}\n    for role, frames, timestep in _SUMMARY_RE.findall(normalized):\n        _require(role not in summary, "gmx_check_summary_duplicate:%s" % role)\n        summary[role] = {"frames": int(frames), "timestep_ps": float(timestep)}\n    _require(set(summary) == {"Step", "Time", "Coords", "Box"},\n             "gmx_check_summary_roles_ne_exact")\n    for role, row in summary.items():\n        _require(row == {"frames": expected_frames, "timestep_ps": cadence},\n                 "gmx_check_summary_ne_expected:%s" % role)\n    return {"progress_rows": len(readings),\n            "first_progress": {"frame": readings[0][0], "time_ps": readings[0][1]},\n            "last_progress": {"frame": readings[-1][0], "time_ps": readings[-1][1]},\n            "last_frame": {"frame": last_rows[0][0], "time_ps": last_rows[0][1]},\n            "summary": summary}\n\n\ndef _validate_check_capture(capture, scan, *, expected_argv, expected_frames,\n                            expected_time_delta_ps):\n    _require(isinstance(capture, dict), "gmx_check_capture_not_map")\n    argv = capture.get("argv")\n    _require(argv == list(expected_argv), "gmx_check_argv_ne_expected")\n    _require(type(capture.get("rc")) is int and capture["rc"] == 0, "gmx_check_rc_ne_zero")\n    stdout = capture.get("raw_stdout_text", capture.get("stdout_text"))\n    stderr = capture.get("raw_stderr_text", "")\n    _require(isinstance(stdout, str) and isinstance(stderr, str), "gmx_check_raw_text_not_str")\n    if "raw_stdout_sha256" in capture:\n        _require(capture["raw_stdout_sha256"] == _sha(stdout.encode("utf-8")),\n                 "gmx_check_stdout_sha_ne")\n    if "raw_stderr_sha256" in capture:\n        _require(capture["raw_stderr_sha256"] == _sha(stderr.encode("utf-8")),\n                 "gmx_check_stderr_sha_ne")\n    parsed = _parse_check_text(stdout + "\\n" + stderr, scan,\n                               expected_frames=expected_frames,\n                               expected_time_delta_ps=expected_time_delta_ps)\n    return {"schema": CHECK_SCHEMA, "argv": list(argv), "rc": 0,\n            "raw_stdout_text": stdout, "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n            "raw_stderr_text": stderr, "raw_stderr_sha256": _sha(stderr.encode("utf-8")),\n            **parsed}\n\n\ndef _verify_bytes_and_capture(raw, capture, *, expected_relpath, expected_size,\n                              expected_sha256, expected_frames, expected_step_delta,\n                              expected_time_delta_ps, expected_argv):\n    scan = _scan_bytes(raw, expected_size=expected_size, expected_sha256=expected_sha256,\n                       expected_frames=expected_frames,\n                       expected_step_delta=expected_step_delta,\n                       expected_time_delta_ps=expected_time_delta_ps)\n    check = _validate_check_capture(capture, scan, expected_argv=expected_argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": expected_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames,\n                             "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef _canonical_absolute_file(path, where):\n    _require(isinstance(path, str) and path.startswith("/"), "%s_not_absolute" % where)\n    _require(path == os.path.realpath(path), "%s_not_canonical" % where)\n    try:\n        info = os.lstat(path)\n    except OSError as exc:\n        raise XtcPhysicalGridError("%s_missing:%s" % (where, exc)) from exc\n    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),\n             "%s_not_regular_nonsymlink" % where)\n    return info\n\n\ndef _scan_path(path, **expected):\n    info = _canonical_absolute_file(path, "xtc_path")\n    with open(path, "rb", buffering=1024 * 1024) as stream:\n        return _scan_stream(stream, info.st_size, **expected)\n\n\ndef capture_and_verify_xtc_grid(*, xtc_path, gmx_realpath, cwd, xtc_relpath, evidence_env,\n                                expected_size, expected_sha256, expected_frames,\n                                expected_step_delta, expected_time_delta_ps):\n    """Produce physical grid evidence using only bound paths and a fixed read-only command.\n\n    There is intentionally no runner, transcript, stdout, or times-text parameter.\n    """\n    _canonical_absolute_file(xtc_path, "xtc_path")\n    _canonical_absolute_file(gmx_realpath, "gmx_realpath")\n    _require(os.access(gmx_realpath, os.X_OK), "gmx_realpath_not_executable")\n    _require(isinstance(cwd, str) and cwd.startswith("/") and cwd == os.path.realpath(cwd)\n             and os.path.isdir(cwd) and not os.path.islink(cwd), "xtc_cwd_not_canonical_directory")\n    _require(isinstance(xtc_relpath, str) and xtc_relpath and not xtc_relpath.startswith("/")\n             and ".." not in xtc_relpath.split("/") and "\\\\" not in xtc_relpath,\n             "xtc_relpath_invalid")\n    _require(os.path.join(cwd, xtc_relpath) == xtc_path, "xtc_path_ne_cwd_relpath")\n    _require(isinstance(evidence_env, dict) and evidence_env\n             and all(isinstance(k, str) and k and isinstance(v, str)\n                     for k, v in evidence_env.items()), "evidence_env_invalid")\n    _require(evidence_env.get("GMX_MAXBACKUP") == "-1", "evidence_env_gmx_maxbackup_ne_minus_one")\n    argv = [gmx_realpath, "check", "-f", xtc_relpath]\n    try:\n        proc = subprocess.run(argv, cwd=cwd, env=dict(evidence_env), stdin=subprocess.DEVNULL,\n                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)\n    except OSError as exc:\n        raise XtcPhysicalGridError("gmx_check_launch_failed:%s" % exc) from exc\n    try:\n        stdout, stderr = proc.stdout.decode("utf-8"), proc.stderr.decode("utf-8")\n    except UnicodeDecodeError as exc:\n        raise XtcPhysicalGridError("gmx_check_output_not_utf8") from exc\n    scan = _scan_path(xtc_path, expected_size=expected_size, expected_sha256=expected_sha256,\n                      expected_frames=expected_frames, expected_step_delta=expected_step_delta,\n                      expected_time_delta_ps=expected_time_delta_ps)\n    capture = {"argv": argv, "rc": proc.returncode,\n               "raw_stdout_text": stdout, "raw_stderr_text": stderr,\n               "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n               "raw_stderr_sha256": _sha(stderr.encode("utf-8"))}\n    check = _validate_check_capture(capture, scan, expected_argv=argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": xtc_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames, "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef validate_persisted_xtc_grid(*, xtc_path, evidence_path):\n    """Read an evidence file by path, then rehash and rescan its physical XTC."""\n    _canonical_absolute_file(evidence_path, "xtc_evidence_path")\n    with open(evidence_path, "rb") as stream:\n        raw_evidence = stream.read()\n    try:\n        evidence = json.loads(raw_evidence.decode("utf-8"))\n    except (UnicodeDecodeError, json.JSONDecodeError) as exc:\n        raise XtcPhysicalGridError("xtc_evidence_not_utf8_json") from exc\n    _require(_canonical(evidence) + b"\\n" == raw_evidence,\n             "xtc_evidence_not_canonical_plus_lf")\n    _require(isinstance(evidence, dict) and evidence.get("schema") == EVIDENCE_SCHEMA,\n             "xtc_evidence_schema_ne")\n    claimed = evidence.get("evidence_digest")\n    unsigned = {k: v for k, v in evidence.items() if k != "evidence_digest"}\n    _require(_is_sha(claimed) and claimed == _sha(_canonical(unsigned)), "xtc_evidence_digest_ne")\n    artifact, expected = evidence.get("artifact"), evidence.get("expected")\n    _require(isinstance(artifact, dict) and set(artifact) == {"relpath", "size", "sha256"},\n             "xtc_evidence_artifact_keys_ne")\n    _require(isinstance(expected, dict)\n             and set(expected) == {"frames", "step_delta", "time_delta_ps"},\n             "xtc_evidence_expected_keys_ne")\n    scan = _scan_path(xtc_path, expected_size=artifact["size"],\n                      expected_sha256=artifact["sha256"], expected_frames=expected["frames"],\n                      expected_step_delta=expected["step_delta"],\n                      expected_time_delta_ps=expected["time_delta_ps"])\n    _require(scan == evidence.get("scan"), "xtc_evidence_scan_ne_physical")\n    check = _validate_check_capture(evidence.get("gmx_check"), scan,\n                                    expected_argv=evidence["gmx_check"].get("argv", []),\n                                    expected_frames=expected["frames"],\n                                    expected_time_delta_ps=expected["time_delta_ps"])\n    _require(check == evidence.get("gmx_check"), "xtc_evidence_check_ne_validated")\n    return evidence\n\n\n__all__ = ["EVIDENCE_SCHEMA", "XtcPhysicalGridError", "capture_and_verify_xtc_grid",\n           "validate_persisted_xtc_grid"]\n'
SCANNER_SHA='521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3'
KERNEL_SHA='c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416'
BS_KERNEL_SHA='94e674f479d8e819a4fed05c7e4ebab7cae238bb33f96e86f8db0853be56daf7'
DECLARATION_SHA='790891b9c081e8c648c3ca9accfce3faf32d2f54dcfd2d007c3e99aa06b2fbdb'
DEFINITIONS_DECLARATION_SHA='745b124e2ccfe6b23aae9563acb51a42c95051aace55ea69751f794433ab1b31'
CANDIDATE_SHA='__FILLED_AT_EXECUTE__'
DEFINITIONS={'kind': 'second-paper exploratory readout of the two-dihedral OFF arm (adapted-M3 G1 KFF/FKF/FFK x saz1-saz3, SC1-BB-BB-SC1 k 75 -> 0, 1200 peptides, 350 ns) on bj1; not formal science derivation; the judgement is the OFF tables script', 'contact': 'cross-peptide aromatic side-chain site MIC distance <= 0.600 nm; dedup residue pair then peptide pair (09-10 declaration §2)', 'sites': 'adapted-M3 PHE SC1/SC2/SC3 (site_counts 3,3); order peptide -> residue -> site; checked per run against the sha-bound PEP_0.itp', 'O': "per peptide |intersection|/|union| of the two PHE residues' partner-peptide sets; empty union missing (never 0); coverage reported", 'd': "MIC distance between the equal-weight site centres of a peptide's two PHE residues, every peptide; distance_mean_nm per frame, equal-frame mean per window/block", 'A_U': 'A = 2R/N (residue contact degree), U = 2M/N (aromatic partner degree), both over all 1200 peptides', 'bs': 'frozen kernel 94e674f4 (R = B + S; R^2 = B^2 + S^2 + 2B.S; ring centre = unweighted three-SC centre; B = second PHE BB minus first PHE BB along the unwrapped three-BB chain); per frame means over all 1200 peptides; interpretive only (design §3), never replaces O', 'bs_check': 'per run the maximum over decoded frames of |mean R (B/S kernel) - mean d (site kernel)| is recorded (bs_mean_R_vs_site_d_max_abs_nm); reported by the judge against 1e-12 nm; not a STOP gate (author item A10)', 'frames': '1-ns grid 0.5..349.5 ns (350 frames); every grid frame enters, whatever its state; 350 ns frame = QC only (XTC vs md.gro, max peptide MIC difference, agreement <= 0.002 nm recorded, not gating), in no window', 'windows': {'primary_ps': [50500, 349500], 'companion_ps': [500, 299500], 'stride_ps': 1000, 'frames_per_window': 300, 'block_frames': 50, 'blocks_per_window': 6, 'primary_blocks_start_ns': [50.5, 100.5, 150.5, 200.5, 250.5, 300.5], 'companion_blocks_start_ns': [0.5, 50.5, 100.5, 150.5, 200.5, 250.5], 'adaptation': '0-50 ns = companion block 1 (0.5-49.5 ns): adaptation / technical record only (design §3), not in the primary window', 'companion_role': 'companion only (29c): never enters the A/Z main contrasts, never replaces the reproduction judgement'}, 'aggregation': 'per frame the O mean over covered peptides; each block and each window separately averages its non-missing frames with equal frame weight; O_frames_with_coverage reported; blocks never reweight the window endpoint', 'concentration': 'per frame 1200*1000/(0.602214076*V_frame) mM; equal-frame mean per window and block; GRO residue-name counts recorded (design §3: actual water / ion counts reported per run)', 'neighbour_list': 'the md.log neighbour-list record written by the OFF launcher is copied from each pass record, never re-parsed', 'priority': 'nice -n 19 (+ ionice -c3 -t when present); program requires niceness >= 19; one process; one execution; first failure stops', 'binding': "only runs in the launch terminal's passed list are bound; the others carry a quoted upstream status (note §7/§8)"}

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
def read_bound(path, expected_sha, limit=20000000):
    require(is_sha256(expected_sha), "expected_sha_not_64hex:"+str(path))
    raw,ident=read_small(path,limit); require(ident["sha256"]==expected_sha, "source_sha_ne:"+str(path)); return raw,ident
def stable(st): return (st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns)
def canonical(v): return json.dumps(v,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def receipt_digest(v): return hashlib.sha256(json.dumps(v,sort_keys=True,ensure_ascii=False,separators=(",",":"),allow_nan=False).encode("utf-8")).hexdigest()
def boot_id():
    p=Path("/proc/sys/kernel/random/boot_id"); return p.read_text().strip() if p.exists() else None
def concentration_mM(n, lengths): return float(n*1000/(0.602214076*np.prod(lengths)))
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

_bs={"__name__":"_unchanged_geometry_decomposition_kernel"}
exec(compile(BS_KERNEL_SOURCE,"<unchanged_geometry_decomposition_kernel>","exec"),_bs)

def current_niceness(): return os.nice(0)
def bind_launch():
    # OFF (note §8): frozen OFF package manifest; separate launch directory (launch_manifest + launch_off.py); OFF build receipt; launch terminal
    # bound by the sha256 of its local copy (COMPLETE or STOP); only the terminal's passed runs are bound (their pass records as in A/Z); every
    # other run gets an upstream status quoted from the bound records; claim, pass and fail records are unbound reads recorded by sha256
    root=Path(ROOT)
    _,pkid=read_bound(root/"package/package_manifest.json",PACKAGE_MANIFEST_SHA)
    lm,lmid=read_bound(root/"launch/launch_manifest.json",LAUNCH_MANIFEST_SHA); lmj=json.loads(lm)
    require(((lmj.get("files") or {}).get("launch_off.py") or {}).get("sha256")==LAUNCH_PY_SHA and lmj.get("package_manifest_sha256")==PACKAGE_MANIFEST_SHA
            and lmj.get("candidate_sha256")==OFF_CANDIDATE_SHA, "launch_manifest_ne")
    _,lpid=read_bound(root/"launch/launch_off.py",LAUNCH_PY_SHA)
    br,brid=read_bound(root/"receipts/build_receipt.json",BUILD_RECEIPT_SHA); brc=json.loads(br)
    require(brc.get("status")==BUILD_STATUS and brc.get("n_runs")==len(ORDER) and brc.get("package_manifest_sha256")==PACKAGE_MANIFEST_SHA
            and brc.get("candidate_sha256")==OFF_CANDIDATE_SHA, "build_receipt_ne")
    require(not os.path.lexists(root/"receipts/build_stop.json"), "build_stop_present")
    for b in BINDINGS:
        require(brc["md_tpr"].get(b["run"])=={"sha256":b["tpr"]["sha256"],"size":b["tpr"]["size"]}, "build_receipt_md_tpr_ne_binding:"+b["run"])
    cl,clid=read_small(root/"receipts/launch.claim.json"); claim=json.loads(cl)
    require(claim.get("schema")==CLAIM_SCHEMA and claim.get("host")==HOST and claim.get("package_manifest_sha256")==PACKAGE_MANIFEST_SHA
            and claim.get("launch_manifest_sha256")==LAUNCH_MANIFEST_SHA and claim.get("build_receipt_sha256")==BUILD_RECEIPT_SHA
            and claim.get("order")==ORDER, "launch_claim_ne")
    require(isinstance(claim.get("lanes"),list) and len(claim["lanes"])==1, "launch_claim_lanes_ne_1")
    te,teid=read_bound(root/"receipts/launch_terminal.json",TERMINAL_SHA); term=json.loads(te); passed=term.get("passed") or []
    require(term.get("schema")==TERMINAL_SCHEMA and term.get("status") in TERMINAL_STATUSES and passed==[r for r in ORDER if r in passed]
            and [b["run"] for b in BINDINGS]==passed, "launch_terminal_ne_bindings")
    passes={}
    for b in BINDINGS:
        name=b["run"]
        require(not os.path.lexists(root/"receipts"/("run_%s.fail.json"%name)), "run_fail_record_present:"+name)
        raw,pid=read_small(root/"receipts"/("run_%s.pass.json"%name)); pas=json.loads(raw)
        require(pas.get("run_id")==name and pas.get("status")==PASS_STATUS and pas.get("returncode")==0 and pas.get("log_finished_mdrun") is True
                and pas.get("outputs_present")=={k:True for k in EXPECTED_OUTPUTS}, "run_pass_record_ne:"+name)
        art=pas.get("artefacts") or {}
        for k in ("md.xtc","md.gro"):
            a=art.get(k) or {}
            require(set(a)=={"size","sha256"} and type(a["size"]) is int and a["size"]>0 and is_sha256(a["sha256"]), "run_pass_artefact_ne:"+name+":"+k)
        passes[name]={"record":pid,"artefacts":{k:dict(art[k]) for k in ("md.xtc","md.gro")},"neighbour_list_md_log":pas.get("neighbour_list_md_log"),
                      "wall_seconds":pas.get("wall_seconds"),"utc_end":pas.get("utc_end")}
    require(len({p["artefacts"]["md.xtc"]["sha256"] for p in passes.values()})==len(BINDINGS), "pass_xtc_sha_not_distinct")
    upstream={}
    for name in ORDER:
        if name in passes: continue
        fail=root/"receipts"/("run_%s.fail.json"%name)
        if os.path.lexists(fail):
            raw,_=read_small(fail); upstream[name]=str(json.loads(raw).get("status"))
        else:
            lists=[k for k in ("failed","not_started","still_running_at_exit") if name in (term.get(k) or [])]
            upstream[name]=term["status"]+":"+(",".join(lists) if lists else "not_listed")
    launch={"package_manifest":pkid,"launch_manifest":lmid,"launch_program":lpid,"build_receipt":brid,
            "launch_claim":{**clid,"utc":claim.get("utc"),"boot_id":claim.get("boot_id"),"lanes":claim["lanes"]},
            "launch_terminal":{**teid,"status":term["status"],"utc":term.get("utc"),"n_passed":len(passed)},"upstream_status":upstream}
    return launch, passes
def gro_composition(gro_bytes):
    lines=gro_bytes.decode("ascii").splitlines(); natoms=int(lines[1]); out={}
    for line in lines[2:2+natoms]:
        k=line[5:10].strip(); out[k]=out.get(k,0)+1
    return out
def bind_az_run(b, pas):
    run=Path(b["dir"]); require(str(run)==ROOT+"/runs/"+b["run"], "run_dir_ne_binding")
    itp,iid=read_bound(run/"PEP_0.itp",b["itp"]["sha256"])
    _,tid=read_bound(run/"md.tpr",b["tpr"]["sha256"]); require(tid["size"]==b["tpr"]["size"], "md_tpr_size_ne_build_receipt")
    g=pas["artefacts"]["md.gro"]; gro,gid=read_bound(run/"md.gro",g["sha256"]); require(gid["size"]==g["size"], "md_gro_size_ne_pass_record")
    template=parse_itp_atoms(itp.decode("utf-8")); bpp=len(template)
    local,counts,residues=aromatic_selection(b["sequence"],template)
    require(counts==b["site_counts"], "site_counts_ne_declared_table")
    mapping=_bs["template_indices"]([t["residue_index"] for t in template],[t["residue_name"] for t in template],[t["bead_name"] for t in template],b["sequence"])
    natoms,gro_xyz=parse_gro_prefix(gro,bpp*N,lambda i:(template[i%bpp]["residue_name"],template[i%bpp]["bead_name"]))
    n_pep=gro_peptide_atoms(gro); require(n_pep==bpp*N, "gro_peptide_atoms_ne_N_copies:%d:%d"%(n_pep,bpp*N))
    xtc={"path":str(run/"md.xtc"),**pas["artefacts"]["md.xtc"]}
    p=Path(xtc["path"]); st=p.lstat(); require(p.is_file() and not p.is_symlink() and st.st_size==xtc["size"], "xtc_stat_ne_pass_record")
    check_xtc_header(p,st,natoms)
    select=np.array([bpp*m+i for m in range(N) for i in local],dtype=int)
    ident={"pass_record":pas["record"],"itp":iid,"tpr":tid,"gro":gid,"xtc":xtc}
    info={"n_molecules":N,"n_molecules_actual_gro":n_pep//bpp,"beads_per_peptide":bpp,"n_solute":bpp*N,"natoms":natoms,"site_counts":counts,
          "aromatic_residues":residues,"bs_mapping":mapping,"gro_composition_by_residue_name":gro_composition(gro)}
    return ident, info, select, gro_xyz, mapping

def summarize(rows):
    out=aggregate(rows); out["concentration_frame_mean_mM"]=float(np.mean([r["concentration_mM"] for r in rows])); return out
def window_layer(rows, bsrows, start, stop):
    r=rows[start:stop]; q=bsrows[start:stop]; require(len(r)==300 and len(q)==300, "window_frames_ne_300")
    return {"start_ns":r[0]["logical_time_ps"]/1000,"end_ns":r[-1]["logical_time_ps"]/1000,"run_mean":summarize(r),"bs_run_mean":_bs["aggregate"](q),
            "blocks":[{"block_index":k,"start_ns":r[k*50]["logical_time_ps"]/1000,"end_ns":r[k*50+49]["logical_time_ps"]/1000,
                       **summarize(r[k*50:(k+1)*50]),"bs":_bs["aggregate"](q[k*50:(k+1)*50])} for k in range(6)]}
def decode_az(xtc_path, expected, natoms_expected, select, site_counts, gro_xyz, n_solute, bpp, mapping):
    require(len(select)==N*sum(site_counts) and n_solute==N*bpp, "selection_ne_N")
    xtc=Path(xtc_path); before=xtc.stat()
    require(not xtc.is_symlink() and before.st_size==expected["size"], "xtc_size_ne_or_symlink")
    ns,frames=scanner_namespace(SCAN_SOURCE,set(WANTED))
    with xtc.open("rb",buffering=8<<20) as handle:
        require(stable(os.fstat(handle.fileno()))==stable(before),"xtc_open_identity_ne")
        scan=ns["_scan_stream"](handle,before.st_size,expected_size=expected["size"],expected_sha256=expected["sha256"],
                                expected_frames=XTC_FRAMES,expected_step_delta=STEP_DELTA,expected_time_delta_ps=TIME_DELTA_PS)
        require(stable(os.fstat(handle.fileno()))==stable(before),"xtc_changed_in_hash")
    require(scan["natoms"]==natoms_expected and scan["file_sha256"]==expected["sha256"] and scan["first_step"]==0 and scan["first_time_ps"]==0.0
            and scan["last_step"]==LAST_STEP and scan["last_time_ps"]==LAST_PS and [f["frame_index"] for f in frames]==WANTED, "scan_or_selection_ne")
    rows=[]; bsrows=[]; row_hash=hashlib.sha256(); header_hash=hashlib.sha256(); qc=None; max_rd=0.0
    require(stable(xtc.stat())==stable(before),"xtc_changed_before_decode")
    with XTCFile(str(xtc),"r") as xdr:
      for frame in frames:
        xdr._bytes_seek(frame["byte_offset"]); data=xdr.read()
        require(data.step==frame["step"] and data.time==frame["time_ps"] and data.x.shape==(natoms_expected,3) and np.isfinite(data.x).all(), "decoded_frame_identity_ne")
        box=np.asarray(data.box,dtype=float); require(np.array_equal(box,np.array(frame["box"]).reshape(3,3)), "decoded_box_ne_header")
        lengths=np.diag(box); require(np.max(np.abs(box-np.diag(lengths)))<1e-12 and (lengths>1.2).all(), "box_not_orthorhombic")
        header_hash.update(canonical(frame)+b"\n")
        result=compute_sites_frame(np.asarray(data.x[select],dtype=float),lengths,N,site_counts,0.600)
        bs=_bs["compute_frame"](np.asarray(data.x[:n_solute],dtype=float).reshape(N,bpp,3),lengths,mapping)
        rd=abs(bs["mean_R_nm"]-result["distance_mean_nm"]); max_rd=max(max_rd,rd)
        if frame["frame_index"]==QC_FRAME:
            delta=np.asarray(data.x[:n_solute],dtype=float)-gro_xyz; delta-=lengths*np.round(delta/lengths)
            me=float(np.linalg.norm(delta,axis=1).max())
            qc={"frame_index":QC_FRAME,"time_ps":float(data.time),"gro_max_peptide_MIC_difference_nm":me,"agreement_within_0_002nm":me<=0.002,
                "gating":False,"metrics":result,"bs":bs}
        else:
            row={"frame_index":frame["frame_index"],"logical_time_ps":frame["time_ps"],"concentration_mM":concentration_mM(N,lengths),
                 "decoded_site_xyz_f32le_sha256":hashlib.sha256(np.ascontiguousarray(data.x[select],dtype="<f4").tobytes()).hexdigest(),**result}
            rows.append(row); bsrows.append(bs); row_hash.update(canonical(row)+b"\n"+canonical(bs)+b"\n")
    require(stable(xtc.stat())==stable(before),"xtc_changed_during_sparse_decode")
    require(qc is not None and len(rows)==350 and [r["logical_time_ps"] for r in rows]==list(range(500,350000,1000)), "output_grid_ne")
    layers={w:window_layer(rows,bsrows,a,z) for w,(a,z) in WINDOW_SLICES.items()}
    for w,(s0,s1) in WINDOW_NS.items():
        require((layers[w]["start_ns"],layers[w]["end_ns"])==(s0,s1) and [q["start_ns"] for q in layers[w]["blocks"]]==[s0+50*k for k in range(6)], "window_bounds_ne:"+w)
    return scan, layers, qc, header_hash.hexdigest(), row_hash.hexdigest(), max_rd

runtime={"python":sys.version.split()[0],"numpy":np.__version__,"scipy":scipy.__version__,"MDAnalysis":MDAnalysis.__version__}
host=socket.gethostname(); boot=boot_id()

niceness=current_niceness(); ionice=os.environ.get("P2_IONICE")
emit({"event":"READOUT_START","utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"node":NODE,"host":host,"boot_id":boot,"scope":SCOPE,
      "runtime":runtime,"niceness":niceness,"ionice":ionice,"scanner_sha256":SCANNER_SHA,"kernel_sha256":KERNEL_SHA,"bs_kernel_sha256":BS_KERNEL_SHA,
      "declaration_sha256":DECLARATION_SHA,"definitions_declaration_sha256":DEFINITIONS_DECLARATION_SHA,"candidate_sha256":CANDIDATE_SHA,
      "definitions":DEFINITIONS,"n_planned_runs":len(BINDINGS)})
completed=0
try:
 require(host==HOST, "hostname_ne")
 require(niceness>=19, "not_lowest_cpu_priority:%d"%niceness)
 try: launch,passes=bind_launch()
 except Exception as exc: raise RuntimeError("launch_records_stop_before_any_decode:"+type(exc).__name__+":"+str(exc)) from None
 emit({"event":"LAUNCH_RECORDS_BOUND","launch":launch,"pass_records":{k:v["record"] for k,v in passes.items()},"upstream_status":launch["upstream_status"]})
 bound=[]
 for b in BINDINGS:
    t0=time.monotonic(); cpu=time.process_time()
    try: ident,info,select,gro_xyz,mapping=bind_az_run(b,passes[b["run"]])
    except Exception as exc: raise RuntimeError("binding_stop_before_any_decode:"+b["run"]+":"+type(exc).__name__+":"+str(exc)) from None
    bound.append((b,ident,info,select,gro_xyz,mapping,time.process_time()-cpu,time.monotonic()-t0))
 require(len(bound)==len(BINDINGS), "binding_count_ne")
 for b,ident,info,select,gro_xyz,mapping,bind_cpu,bind_wall in bound:
    t0=time.monotonic(); cpu=time.process_time(); pas=passes[b["run"]]
    emit({"event":"RUN_START","run":b["run"],"completed":completed})
    scan,layers,qc,hid,rid,max_rd=decode_az(ident["xtc"]["path"],ident["xtc"],info["natoms"],select,tuple(info["site_counts"]),gro_xyz,info["n_solute"],
                                            info["beads_per_peptide"],mapping)
    result={"run":b["run"],"sequence":b["sequence"],"arm":b["arm"],"replicate":b["replicate"],"common_id":b["common_id"],"model":MODEL_LABEL,
            "status":"EXPLORATORY_OFF_ARM_READOUT_PASS_NOT_FORMAL_SCIENCE_AUTH","source_identity":ident,
            "launch_pass":{"neighbour_list_md_log":pas["neighbour_list_md_log"],"wall_seconds":pas["wall_seconds"],"utc_end":pas["utc_end"]},
            "xtc_scan":{k:scan[k] for k in ("file_sha256","frames","natoms","header_grid_digest","first_step","first_time_ps","last_step","last_time_ps")},
            **info,"selected_time_grid":{"first_ps":500,"last_ps":349500,"stride_ps":1000,"n_analysis_frames":350,"n_qc_frames":1,"qc_ps":int(LAST_PS)},
            "bs_mean_R_vs_site_d_max_abs_nm":max_rd,"frame_identity_digest":hid,"frame_result_digest":rid,"layers":layers,"final_xtc_vs_GRO_qc":qc,
            "cpu_seconds":bind_cpu+time.process_time()-cpu,"wall_seconds":bind_wall+time.monotonic()-t0}
    completed+=1; emit({"event":"RUN_READOUT_COMPLETE","result":result,"completed":completed})
 emit({"event":"ALL_COMPLETE","n_runs":completed,"wall_seconds":time.monotonic()-started,"utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"no_MD":True,"remote_writes":0})
except Exception as exc:
 emit({"event":"READOUT_STOP_NOT_PRODUCTION_FAILURE","completed":completed,"error":type(exc).__name__+":"+str(exc),"wall_seconds":time.monotonic()-started})

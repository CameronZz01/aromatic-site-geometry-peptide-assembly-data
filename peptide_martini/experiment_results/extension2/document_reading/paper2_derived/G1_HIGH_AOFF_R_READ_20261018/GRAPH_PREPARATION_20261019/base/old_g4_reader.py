import hashlib,json
NODE='m3'
HOST='<node-host>'
MODEL='M3'
MODEL_LABEL='adapted-M3'
N=600
SITE_TABLE={'PHE': ['SC1', 'SC2', 'SC3'], 'TYR': ['SC1', 'SC2', 'SC3', 'SC4'], 'TRP': ['SC1', 'SC2', 'SC3', 'SC4', 'SC5']}
AA3={'A': 'ALA', 'C': 'CYS', 'D': 'ASP', 'E': 'GLU', 'F': 'PHE', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'K': 'LYS', 'L': 'LEU', 'M': 'MET', 'N': 'ASN', 'P': 'PRO', 'Q': 'GLN', 'R': 'ARG', 'S': 'SER', 'T': 'THR', 'V': 'VAL', 'W': 'TRP', 'Y': 'TYR'}
ROOT='<node>/second_paper_scfix_dihedral_off_low_v0_1'
PACKAGE_MANIFEST_SHA='191fbcbabaf3a79cca6cd729ddd921e65a854521bfea427ec9cf4f5139aa21b8'
PREP_CANDIDATE_SHA='5db70ee75feef49ab64d19c5ee85aa012eb272384c085440f908bef7ee839446'
LAUNCH_PY_NAME='launch_g4low.py'
LAUNCH_PY_SHA='eb0d03e43e796fbd89320d993520069fe1a67e9b3544d9c28e05cf54fc4e3413'
BUILD_RECEIPT_SHA='641e0534085c4fc464a30efcfae88066e2e96722f7de68ac11ee262344a349bf'
TERMINAL_SHA='a574772b67e23e61d69e3a00573f9ad3f3610522bfa02c1dcaeb51a132cb474d'
BUILD_STATUS='G4LOW_BUILD_PASS_NOT_MD_AUTH'
ORDER=['KWW_slo1_A', 'KWW_slo1_OFF', 'WKW_slo1_A', 'WKW_slo1_OFF', 'KWW_slo2_A', 'KWW_slo2_OFF', 'WKW_slo2_A', 'WKW_slo2_OFF', 'KWW_slo3_A', 'KWW_slo3_OFF', 'WKW_slo3_A', 'WKW_slo3_OFF']
PASS_STATUS='G4LOW_RUN_TECHNICAL_PASS_350NS_NOT_FORMAL_600NS'
TERMINAL_STATUSES=['G4LOW_LAUNCH_COMPLETE_12_OF_12', 'G4LOW_LAUNCH_STOP_NO_RETRY']
CLAIM_SCHEMA='second-paper-g4low-aoff-launch-claim-v0.1'
TERMINAL_SCHEMA='second-paper-g4low-aoff-launch-terminal-v0.1'
EXPECTED_OUTPUTS=['md.cpt', 'md.edr', 'md.gro', 'md.log', 'md.xtc']
MAX_LANES=3
SCOPE='M3_M3_G4LOW_AOFF_KWW_WKW_A_OFF_350ns'
BINDINGS=[{'run': 'KWW_slo1_A', 'sequence': 'KWW', 'arm': 'A', 'replicate': 'slo1', 'common_id': 'KWW_slo1', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo1_A', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo1_A/PEP_0.itp', 'sha256': '81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9', 'package_relpath': 'itp/KWW_A.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo1_A/md.tpr', 'sha256': '2987b88b434763cf77f48eb99b9c5dd34236064f9808df3cf3c0cd3adaecc6c8', 'size': 1609068}, 'site_counts': [5, 5]}, {'run': 'KWW_slo1_OFF', 'sequence': 'KWW', 'arm': 'OFF', 'replicate': 'slo1', 'common_id': 'KWW_slo1', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo1_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo1_OFF/PEP_0.itp', 'sha256': '1c84df2421c62c57209d6e79f1715ff951ae86c08e6c37a18fe5589e62b1a272', 'package_relpath': 'itp/KWW_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo1_OFF/md.tpr', 'sha256': '22e2f529146b0d81d671b5b9202576d3d5c3e925e5cf1115fc940dc04c5f56f0', 'size': 1608980}, 'site_counts': [5, 5]}, {'run': 'WKW_slo1_A', 'sequence': 'WKW', 'arm': 'A', 'replicate': 'slo1', 'common_id': 'WKW_slo1', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo1_A', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo1_A/PEP_0.itp', 'sha256': 'f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5', 'package_relpath': 'itp/WKW_A.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo1_A/md.tpr', 'sha256': 'abab6d89fbc209338c1333c1026aeafa481b5a2611a9c17f6018d2d9a94013e2', 'size': 1601568}, 'site_counts': [5, 5]}, {'run': 'WKW_slo1_OFF', 'sequence': 'WKW', 'arm': 'OFF', 'replicate': 'slo1', 'common_id': 'WKW_slo1', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo1_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo1_OFF/PEP_0.itp', 'sha256': '964de2733594c1abdb5ea77d8c2f994e8dda1b62545a3d4c51abd54d8943f909', 'package_relpath': 'itp/WKW_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo1_OFF/md.tpr', 'sha256': '6f9f8b55e11c1e0ed1e04b578270b2ddf5ec1ad485c4c950f8c10c6894b99a62', 'size': 1601480}, 'site_counts': [5, 5]}, {'run': 'KWW_slo2_A', 'sequence': 'KWW', 'arm': 'A', 'replicate': 'slo2', 'common_id': 'KWW_slo2', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo2_A', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo2_A/PEP_0.itp', 'sha256': '81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9', 'package_relpath': 'itp/KWW_A.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo2_A/md.tpr', 'sha256': 'f7fa9214522a9a5c9fd80352e6c168f0475c8fea82eade70d9fb23f99fa95fb8', 'size': 1607396}, 'site_counts': [5, 5]}, {'run': 'KWW_slo2_OFF', 'sequence': 'KWW', 'arm': 'OFF', 'replicate': 'slo2', 'common_id': 'KWW_slo2', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo2_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo2_OFF/PEP_0.itp', 'sha256': '1c84df2421c62c57209d6e79f1715ff951ae86c08e6c37a18fe5589e62b1a272', 'package_relpath': 'itp/KWW_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo2_OFF/md.tpr', 'sha256': 'ca20acea9c42c305469e485edabdee04a581dffeb16a1182302a0dd776503a87', 'size': 1607308}, 'site_counts': [5, 5]}, {'run': 'WKW_slo2_A', 'sequence': 'WKW', 'arm': 'A', 'replicate': 'slo2', 'common_id': 'WKW_slo2', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo2_A', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo2_A/PEP_0.itp', 'sha256': 'f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5', 'package_relpath': 'itp/WKW_A.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo2_A/md.tpr', 'sha256': '526a350841a07d0e0aa537a4e7c94789f38cea097c887e41257886d582690775', 'size': 1600896}, 'site_counts': [5, 5]}, {'run': 'WKW_slo2_OFF', 'sequence': 'WKW', 'arm': 'OFF', 'replicate': 'slo2', 'common_id': 'WKW_slo2', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo2_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo2_OFF/PEP_0.itp', 'sha256': '964de2733594c1abdb5ea77d8c2f994e8dda1b62545a3d4c51abd54d8943f909', 'package_relpath': 'itp/WKW_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo2_OFF/md.tpr', 'sha256': 'c8d2e032535c0143091860a09de105379bec8f901763426edc8a1216642f6fce', 'size': 1600808}, 'site_counts': [5, 5]}, {'run': 'KWW_slo3_A', 'sequence': 'KWW', 'arm': 'A', 'replicate': 'slo3', 'common_id': 'KWW_slo3', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo3_A', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo3_A/PEP_0.itp', 'sha256': '81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9', 'package_relpath': 'itp/KWW_A.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo3_A/md.tpr', 'sha256': '4c0ba12f3367a9c7f4264e55c0b8218157c13752210cc974d72b8acee844b05f', 'size': 1609696}, 'site_counts': [5, 5]}, {'run': 'KWW_slo3_OFF', 'sequence': 'KWW', 'arm': 'OFF', 'replicate': 'slo3', 'common_id': 'KWW_slo3', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo3_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo3_OFF/PEP_0.itp', 'sha256': '1c84df2421c62c57209d6e79f1715ff951ae86c08e6c37a18fe5589e62b1a272', 'package_relpath': 'itp/KWW_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/KWW_slo3_OFF/md.tpr', 'sha256': '581e5395a985ea8117c6904911b9394cd602f597311efdab9d3ffb9cd19a6137', 'size': 1609608}, 'site_counts': [5, 5]}, {'run': 'WKW_slo3_A', 'sequence': 'WKW', 'arm': 'A', 'replicate': 'slo3', 'common_id': 'WKW_slo3', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo3_A', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo3_A/PEP_0.itp', 'sha256': 'f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5', 'package_relpath': 'itp/WKW_A.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo3_A/md.tpr', 'sha256': '5411f36f4d37e181f79ca57f15af8cc3ea44491d6d0c1ae1e833056b12db617c', 'size': 1601568}, 'site_counts': [5, 5]}, {'run': 'WKW_slo3_OFF', 'sequence': 'WKW', 'arm': 'OFF', 'replicate': 'slo3', 'common_id': 'WKW_slo3', 'dir': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo3_OFF', 'itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo3_OFF/PEP_0.itp', 'sha256': '964de2733594c1abdb5ea77d8c2f994e8dda1b62545a3d4c51abd54d8943f909', 'package_relpath': 'itp/WKW_OFF.itp'}, 'tpr': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/runs/WKW_slo3_OFF/md.tpr', 'sha256': '84a612b0ad846eeb2214aa3266ed5ed2dcbec629ddf7e868bdfeccd9434be9a7', 'size': 1601480}, 'site_counts': [5, 5]}]
PKG_ROOT='<node>/first_paper_future_analysis_v0_4'
CODE=[{'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/association_contract.py', 'sha256': '1fc0a82f67e23d391971ee2062dbec29b6739348a66a53885a71c03747c480d3', 'size': 27126}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/association_null_v0_2.py', 'sha256': 'f7fe2f6896c97c156892276366b6e00b5883f6691dd9535affa940e08162ad7f', 'size': 25501}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/box_dmol_audit.py', 'sha256': 'c34aa9e5d6ee81b980bf23ffaf1f77ec7eb18ee52204653595236fb8e1fb29e9', 'size': 30316}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/gate1_analysis.py', 'sha256': 'b7251efd0f02a97d3617cae886c19cbebf2f865d5448d0e575e2d979d682d474', 'size': 43265}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/gate1b_late_marks_extract.py', 'sha256': '9ad0a072ab053a72f59b9225f3285a77684c479f3b4d207164230a139087cb6c', 'size': 17927}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/gate1b_late_marks_reduce.py', 'sha256': 'e297816bc39a0e7a8f2073b06297f4ec68c67b4b77c2360c0781dc9eb03cc8a6', 'size': 33425}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/martini21_mass_map.py', 'sha256': 'f102b7f7ac2290a231ff5b28b22805e8f286653a7ef28353d32c8bdffae5e8f6', 'size': 6958}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/morphology_engine_v2.py', 'sha256': '7ffafc3a8761ad746bca1b577be268b9dbab10bd83ac916114a70a51d7271227', 'size': 8016}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/morphology_engine_v21.py', 'sha256': '83100a491eddd465569978e8d7b1884c1cdad0c661a9e2e453c77396ac526785', 'size': 22007}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/morphology_marks.py', 'sha256': 'cc4fed1f1706ec8c9cc2ce4ac0d769b338724b3fe8db174d9f5e14ae8832b5f1', 'size': 12957}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/morphology_pairing.py', 'sha256': '6f77126aa5e0486d2b0b0362e998fed278f2e9236d7b96ff1f7216ef168f4a2e', 'size': 24977}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/morphology_verifier.py', 'sha256': '68a82910164aefd75feb05b72a698e404070b15d0f90ebaef7ae8d1ee2a9e504', 'size': 25212}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/pairing_A_plan.py', 'sha256': '691ef9cc0c3a5deaf5bb8313a53bda2169c4bc86fc8d6e8816786fb1a727cfc2', 'size': 24732}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/pairing_asset.py', 'sha256': 'bc1e91f07c1169fd98cef72bdcec39852c0d8fde34081f97a7d2be2b308e961d', 'size': 39820}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/pairing_registry.py', 'sha256': '23a0d9e2f4f00db3bef3c352cf02f93d3aeda6e37140a660b35218e90f1ef5b7', 'size': 59177}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/panel114_marks.py', 'sha256': '996eab03f21f319e233a9f1b67a8f8b53ed65e1d845eba2efecc956b34eb4854', 'size': 37223}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/scripts/panel114_marks_reduce.py', 'sha256': 'c876491ba3d83fc7bad6ee1aa13bd76dca044c694045816da802c700d1adadf0', 'size': 56120}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/test_wp2_m3_reconstruction_pipeline_v0_1.py', 'sha256': '037b0451267ffe0699673a9496eddfe83bedcdc8c1f907aac33714be086efe85', 'size': 10347}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_b2_execution_plan.py', 'sha256': 'c6093939e06f2f81f48f227e529afd6c2cb93abc29f65dd9ea15d8399286b303', 'size': 16980}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_b2_reference_construction_contract_v0_1.py', 'sha256': 'db4bb82b9c95eaa8ecc7b4de6a18a95b6be9114e53a5ae5d330d93567a47c933', 'size': 23321}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_b2_reference_construction_contract_v0_2.py', 'sha256': '4b5ee2786025c4f5702c8987466387851a41db0f6b04e677f8b98020754bff1f', 'size': 14484}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_bundle_functions.py', 'sha256': '4d52c03182f06ae740cc57f3cdbea81189eb6b0d73450a95e3c1d8957f5efb66', 'size': 13105}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_bundle_reducer.py', 'sha256': '0f135a9b4c24376f177a18e3cd8033d7a93747874ce694f0613afadf1c7d858a', 'size': 33478}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_four_arm_stratified_frame_identity_v0_1.py', 'sha256': '1b653172d8435b6eb2b71aef6b41167405252de3b158518920c64c02320314c3', 'size': 31086}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_late_arm.py', 'sha256': '35cb8be5c60fa27e46ff34fab09d594a635316b3d25e21a378d590133bfa3e9d', 'size': 10959}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_actual_null_cluster_generator_v0_2.py', 'sha256': '7b5e3e33da210ac1e73ed2a894e3759b4a3b9f0e7de12c4e158341438c2b3dd2', 'size': 52506}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_actual_null_final_evaluator_v0_1.py', 'sha256': 'e2ed6d704e711e7154df520286e5c8320bbefaf8a39f0f62d1ee4dc92a75aac5', 'size': 8002}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_actual_null_stream_runner_v0_1.py', 'sha256': '17afd6e47053cb267bc52acfc201756dbcc75106eeeccf5606f1fb31eb42d942', 'size': 36833}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_association_null_verifier_v0_1.py', 'sha256': '30718270ca5e5e7420a561e6f4a11e64dea101ed4eeb267d0474a2b984f4ef10', 'size': 17233}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_bundle_plan_v0_1.py', 'sha256': '60507118744fd895205d841aae2de7c00b0d9da823216e2fbc063b4398fca4e4', 'size': 25861}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_component_ruler_v0_1.py', 'sha256': '038660e578685f5fbbd1594bd70d8cfa346d9c3812ab9cf7cacd05b9506608a2', 'size': 18324}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_deployment_gate_v0_1.py', 'sha256': 'da10d02da8d497f335e60a6f01496dc2ba14e1d0f44bfb2dea9eeee61461e68b', 'size': 6160}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_exact38_itp_closure_adapter_v0_1.py', 'sha256': 'fb68d389b9fc34a9d39fcb46ce5f8d9302db58a20618d6ca8b184e6ed09afa47', 'size': 13224}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_exact38_registry_v0_2.py', 'sha256': 'c6a28e3cf95f8d5dfabace80c8a27fb1e9c93908937c531e6cfbf36b0c376609', 'size': 21088}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_execution_bundle_v0_1.py', 'sha256': '1eb2f3eae362b6dc454768782bfa75c3f71ca5e2f7b6909731f229d2a2a54f74', 'size': 7143}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_execution_contract_v0_1.py', 'sha256': '20633f9c0035f269b44bc066de066ee0449629a9ba87b0cc7609b9b1b2416751', 'size': 8969}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_finite_stage_core_v0_1.py', 'sha256': '80e675c6b2fd769fa4c7cf5c5457b5eecc56ea2b7291e2f82110031883d8adc3', 'size': 5826}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_graph_ruler_v0_2.py', 'sha256': '259e6ff10e423fd798489f05889093e777e134a6b3dd7a88498d12d7441adf7d', 'size': 11480}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_prep_pack_v0_1.py', 'sha256': '9174f15c1b995177aabc2bf70da2fff0ba36056c389eba20a80294edeaad9d68', 'size': 19009}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_prep_physical_formats_v0_1.py', 'sha256': '179ce0d0fd67833632e0d7d14270e193411b2afe0a90f1ed62752f51b442e4b4', 'size': 42806}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_prep_runner_v0_1.py', 'sha256': '9977272a7704514859dcccbedb53c34af6d4ef168daa36e9fc3cf088592537f2', 'size': 175292}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_prep_source_package_v0_1.py', 'sha256': '909ecec9f1d182a89abcf067b6e9b9915115a6cc9afd1fc0a8196e213f497c6d', 'size': 18999}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_reconstruction_gates_v0_1.py', 'sha256': 'a74bc21000ab291281b2033c4b683b311cc0fe1f00da4258d7215d9ebaa3fdae', 'size': 26520}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_reconstruction_pipeline_coordinator_v0_1.py', 'sha256': 'c677a849c234d59e694b5cd836c5e4479d5e105fbdd7e1139797594fc0f90162', 'size': 23963}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_reconstruction_producer_v0_1.py', 'sha256': '0e892070d8ad733798a427b005f960a5c12f9e8e9e22e67f8a019bf892607088', 'size': 5045}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_smoke_manifest_hold_v0_1.py', 'sha256': '2ddbf0bedc0c4fd9c239b0a9d652292cea55d7f42869faa45ebf2fad57ec69ef', 'size': 36274}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_smoke_runner_v0_1.py', 'sha256': '915c3db07b6e32e19c91b07df40cc86877fc56553821e951c2e6fc66f0dfbcc7', 'size': 149593}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_smoke_source_package_v0_1.py', 'sha256': '9a92e6a71da0cc2b45e90e93291b31f4a4c03c4114635ae90dcb134fbb980f50', 'size': 59982}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_smoke_wrapper_renderer_v0_1.py', 'sha256': 'bdb1ab09e5525c09aa58efdb77f43b16ae89da079c055d70c3aceb6ecb63df28', 'size': 35211}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_stable_cuda_jit_v0_1.py', 'sha256': '71defba4139bdb3f77d18c1ef3c83d8c1acdd22f851fdb1cf73dc96774eb7ce0', 'size': 33018}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_stage2_assets_v0_1.py', 'sha256': 'fd6cd629893b0007510a9ce651a642453f7c03158e143398e165056079fd2eeb', 'size': 25860}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_tier1_parser_v0_1.py', 'sha256': 'eb3b840a78b3f363d7e5809b7ec434600a9875f0c568f78219162398a3a00b9c', 'size': 4674}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_tier2_package_v0_1.py', 'sha256': 'e92433952054fe6274ad55566a6c7faa84749d20d0d621807f13ab6ead873eb3', 'size': 39620}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_topology_adapter_v0_1.py', 'sha256': 'e1a0db95b8a6a862ccb7880047057b86c40b29ea5abfc02ff93f3cc1930b834e', 'size': 6500}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_m3_xtc_physical_grid_v0_1.py', 'sha256': '521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3', 'size': 18953}, {'path': '<node>/first_paper_future_analysis_v0_4/analysis/morphology/wp2/wp2_reducer_functions.py', 'sha256': '9fa96f1e9f9ddc98ec2cf574034a9b6aa583b3fdb580a2e63f8699641b61767f', 'size': 7367}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/M2_effective_topology_summary_20260907.py', 'sha256': '811ca0ccd66f00061d28e498389867b48e8bbd95c2560966ad19ef8f305893a8', 'size': 19017}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_batch.py', 'sha256': '05acf91c5a5cb163ae1f2e88e16cad786f5aadfe73b3ec5e5e95d5c3834970ac', 'size': 22862}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_contacts.py', 'sha256': '84dacdb3379a9d709af8b74c3630d82f44d843c0b37ab6d1af1f911d68f4f355', 'size': 8239}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_identity.py', 'sha256': '2ced6c7999bf0bef0a7202f67886309871bff61285e2392f02ee4b9b7fe24710', 'size': 25210}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_mass.py', 'sha256': 'ef9025c5376bb8ecfc862fc01614c3dd830c38c1a31a499904be0272d2e629d0', 'size': 19085}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_null.py', 'sha256': '954276d334da67e16fd2de0c8f6817267889c4e09098a42fe6c0212ee0f36c60', 'size': 33267}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_plan.py', 'sha256': 'e9b80050c5bd8228f4ece8c13c4375d54bc08f95012f86d81ee29b12c1a378b8', 'size': 13670}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_future_reader.py', 'sha256': '23d84835dbac875dc4075741beb64e1d51a5b43347f82314f0dfaf8564ecbb7b', 'size': 22235}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/first_paper_m3_mass_correction.py', 'sha256': 'dd60e18f41ed1e5560f0ccca4a8ee076fd35c43ec8787202ddc566b2cb2b40ab', 'size': 42216}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/second_paper_m3_xtc_grid_readonly_20260907.py', 'sha256': '4c45f5d369f43a64f5565a6bb8746ef05665fa5d5e44ce7bede7b0476b61745c', 'size': 16624}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_batch.py', 'sha256': '831ccfe699ab6af91a94cb5c700cff29398e737bfc9844de32eabd640d4ae4fe', 'size': 8701}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_contacts.py', 'sha256': '326cc49da3e13dbb6fb4e411b0fcb6a3e0a641513614844188f9028b8e299b81', 'size': 14072}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_identity.py', 'sha256': '8eccf8e44efe478d72e8f5535b5e1548c3336e4ae1bba5e03a528bb80670ba24', 'size': 11200}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_mass.py', 'sha256': '125968175eeceaead1e00635a29d3031d1409b2a4928ff43c88155192079fcbd', 'size': 13692}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_null.py', 'sha256': '34c80cd6f9f8fa6f6fe5dab82a43217f4f1cf07f1208f1770d236735efb434f2', 'size': 15090}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_plan.py', 'sha256': '9b054e9c0b4f4b7ca1b81935ea07ace6decd029caad010a45c10da1a0426829e', 'size': 8030}, {'path': '<node>/first_paper_future_analysis_v0_4/experiment_results/extension2/document_reading/test_first_paper_future_reader.py', 'sha256': '715bec0ab8d4650915b7672e713570a6a36060015cd2c1733982420a0dec6890', 'size': 18276}]
CODE_LIST_SHA='06792e9ad2f6b50f2f06ab8a78cce698cde5a27d0ad7216334016138d0993144'
RULE='bead_disjoint_matching_ge_2'
GRAPH_INPUTS={'KWW': {'native_itp': {'path': '<node>/m3_exact38_stage2_v0_4/native_itp/exact38/KWW.itp', 'size': 3092, 'sha256': '3c62ecd702c803cebe2160cf720b6362ccbc4cc3808eb91b90e57e1aeb5893d3'}, 'ff': {'path': '<node>/first_paper_future_analysis_v0_4/martini3/martini_v3.0.0.itp', 'size': 16030960, 'sha256': '0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894'}, 'adapted_itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/package/itp/KWW_A.itp', 'size': 3092, 'sha256': '81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9'}}, 'WKW': {'native_itp': {'path': '<node>/m3_exact38_stage2_v0_4/native_itp/exact38/WKW.itp', 'size': 3093, 'sha256': 'ebd2d0f8323866449c17e959bf3ff8f805f1cf161e18f0895644ab39fb70bcaf'}, 'ff': {'path': '<node>/first_paper_future_analysis_v0_4/martini3/martini_v3.0.0.itp', 'size': 16030960, 'sha256': '0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894'}, 'adapted_itp': {'path': '<node>/second_paper_scfix_dihedral_off_low_v0_1/package/itp/WKW_A.itp', 'size': 3093, 'sha256': 'f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5'}}}
NULL_0_60={'context': {'path': '<node>/null_run_m3_v0_1/prod/results/context_0_60.json', 'size': 300378, 'sha256': 'f77a40c240ee4be70fff02cd7f010355d795e835d3141889e79ff8053d59946c'}, 'result': {'path': '<node>/null_run_m3_v0_1/prod/results/result_0_60.json', 'size': 233615, 'sha256': 'f5314af1a31ac3bf0ce251a678de74429d6cdce18c2dcb44988cc4865c63a20e'}}
NULL_CONTEXT_DIGEST='a5554890789397daeda9397e28c9bcc91801db5b48794bb721c4230503f55633'
NULL_EVALUATION_DIGEST='f5f29686ec3de1de4036b53abc0c1cae5871593f69ee9c1744cb67e452672619'
LAGS_NS=(1, 3, 10, 30, 100)
N_STARTS=200
STRATA=(('1-4', 1, 4), ('5-8', 5, 8), ('9-12', 9, 12), ('>=13', 13, None))
RESULT_STATUS='EXPLORATORY_G4LOW_AOFF_READOUT_PASS_NOT_FORMAL_SCIENCE_AUTH'
XTC_FRAMES=17501
STEP_DELTA=1000
TIME_DELTA_PS=20.0
LAST_STEP=17500000
LAST_PS=350000.0
WANTED=[25, 75, 125, 175, 225, 275, 325, 375, 425, 475, 525, 575, 625, 675, 725, 775, 825, 875, 925, 975, 1025, 1075, 1125, 1175, 1225, 1275, 1325, 1375, 1425, 1475, 1525, 1575, 1625, 1675, 1725, 1775, 1825, 1875, 1925, 1975, 2025, 2075, 2125, 2175, 2225, 2275, 2325, 2375, 2425, 2475, 2525, 2575, 2625, 2675, 2725, 2775, 2825, 2875, 2925, 2975, 3025, 3075, 3125, 3175, 3225, 3275, 3325, 3375, 3425, 3475, 3525, 3575, 3625, 3675, 3725, 3775, 3825, 3875, 3925, 3975, 4025, 4075, 4125, 4175, 4225, 4275, 4325, 4375, 4425, 4475, 4525, 4575, 4625, 4675, 4725, 4775, 4825, 4875, 4925, 4975, 5025, 5075, 5125, 5175, 5225, 5275, 5325, 5375, 5425, 5475, 5525, 5575, 5625, 5675, 5725, 5775, 5825, 5875, 5925, 5975, 6025, 6075, 6125, 6175, 6225, 6275, 6325, 6375, 6425, 6475, 6525, 6575, 6625, 6675, 6725, 6775, 6825, 6875, 6925, 6975, 7025, 7075, 7125, 7175, 7225, 7275, 7325, 7375, 7425, 7475, 7525, 7575, 7625, 7675, 7725, 7775, 7825, 7875, 7925, 7975, 8025, 8075, 8125, 8175, 8225, 8275, 8325, 8375, 8425, 8475, 8525, 8575, 8625, 8675, 8725, 8775, 8825, 8875, 8925, 8975, 9025, 9075, 9125, 9175, 9225, 9275, 9325, 9375, 9425, 9475, 9525, 9575, 9625, 9675, 9725, 9775, 9825, 9875, 9925, 9975, 10025, 10075, 10125, 10175, 10225, 10275, 10325, 10375, 10425, 10475, 10525, 10575, 10625, 10675, 10725, 10775, 10825, 10875, 10925, 10975, 11025, 11075, 11125, 11175, 11225, 11275, 11325, 11375, 11425, 11475, 11525, 11575, 11625, 11675, 11725, 11775, 11825, 11875, 11925, 11975, 12025, 12075, 12125, 12175, 12225, 12275, 12325, 12375, 12425, 12475, 12525, 12575, 12625, 12675, 12725, 12775, 12825, 12875, 12925, 12975, 13025, 13075, 13125, 13175, 13225, 13275, 13325, 13375, 13425, 13475, 13525, 13575, 13625, 13675, 13725, 13775, 13825, 13875, 13925, 13975, 14025, 14075, 14125, 14175, 14225, 14275, 14325, 14375, 14425, 14475, 14525, 14575, 14625, 14675, 14725, 14775, 14825, 14875, 14925, 14975, 15025, 15075, 15125, 15175, 15225, 15275, 15325, 15375, 15425, 15475, 15525, 15575, 15625, 15675, 15725, 15775, 15825, 15875, 15925, 15975, 16025, 16075, 16125, 16175, 16225, 16275, 16325, 16375, 16425, 16475, 16525, 16575, 16625, 16675, 16725, 16775, 16825, 16875, 16925, 16975, 17025, 17075, 17125, 17175, 17225, 17275, 17325, 17375, 17425, 17475, 17500]
QC_FRAME=17500
WINDOW_SLICES={'primary': [50, 350], 'companion': [0, 300]}
WINDOW_NS={'primary': [50.5, 349.5], 'companion': [0.5, 299.5]}
SCAN_SOURCE='"""Strict physical XTC time-grid evidence shared by M3 smoke and production.\n\nThe public producer is path-only.  It runs exactly ``gmx check -f <xtc>`` and\nindependently scans every XTC/XDR frame header from the bound physical file.\nGROMACS progress output is deliberately treated as a sparse progress display,\nnot as a complete frame list.  Complete-grid authority comes from the XTC\nheaders, while the fixed ``gmx check`` transcript must independently report the\nsame frame count, cadence, atom count, first frame, and last frame.\n\nNo trajectory coordinates are decoded, no third-party package is imported, and\nthis module never opens an output file.\n"""\nfrom __future__ import annotations\n\nimport hashlib\nimport io\nimport json\nimport math\nimport os\nimport re\nimport stat\nimport struct\nimport subprocess\n\n\nEVIDENCE_SCHEMA = "adapted-m3-physical-xtc-grid-evidence-v0.1"\nSCAN_SCHEMA = "adapted-m3-streaming-xtc-xdr-header-scan-v0.1"\nCHECK_SCHEMA = "adapted-m3-gmx-check-structured-transcript-v0.1"\nXTC_MAGIC = 1995\n_SHA_RE = re.compile(r"^[0-9a-f]{64}$")\n_NUMBER = r"[-+]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[Ee][-+]?\\d+)?"\n_READING_RE = re.compile(\n    r"Reading\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_LAST_RE = re.compile(r"Last\\s+frame\\s+(\\d+)\\s+time\\s+(%s)" % _NUMBER)\n_ATOM_RE = re.compile(r"(?m)^\\s*#\\s*Atoms\\s+(\\d+)\\s*$")\n_SUMMARY_RE = re.compile(\n    r"(?m)^\\s*(Step|Time|Coords|Box)\\s+(\\d+)\\s+(%s)\\s*$" % _NUMBER)\n\n\nclass XtcPhysicalGridError(Exception):\n    """Fail-closed refusal in physical XTC grid validation."""\n\n\ndef _require(condition, reason):\n    if not condition:\n        raise XtcPhysicalGridError(reason)\n\n\ndef _sha(raw):\n    return hashlib.sha256(bytes(raw)).hexdigest()\n\n\ndef _canonical(value):\n    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,\n                      allow_nan=False).encode("utf-8")\n\n\ndef _is_sha(value):\n    return isinstance(value, str) and _SHA_RE.fullmatch(value) is not None\n\n\ndef _exact_int(value, where, *, positive=False):\n    _require(type(value) is int, "%s_not_int" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return value\n\n\ndef _finite_number(value, where, *, positive=False):\n    _require(type(value) in (int, float) and math.isfinite(value), "%s_not_finite" % where)\n    if positive:\n        _require(value > 0, "%s_not_positive" % where)\n    return float(value)\n\n\nclass _HashedReader:\n    def __init__(self, stream, size):\n        self.stream = stream\n        self.size = size\n        self.offset = 0\n        self.hasher = hashlib.sha256()\n\n    def read_exact(self, count, where):\n        _require(type(count) is int and count >= 0, "xtc_read_count_invalid:%s" % where)\n        _require(self.offset + count <= self.size, "xtc_payload_past_eof:%s" % where)\n        chunks, remaining = [], count\n        while remaining:\n            chunk = self.stream.read(min(remaining, 1024 * 1024))\n            _require(isinstance(chunk, (bytes, bytearray)) and chunk,\n                     "xtc_short_read:%s" % where)\n            chunks.append(bytes(chunk))\n            self.hasher.update(chunk)\n            self.offset += len(chunk)\n            remaining -= len(chunk)\n        return b"".join(chunks)\n\n    def read_magic_or_eof(self):\n        if self.offset == self.size:\n            return None\n        return self.read_exact(4, "magic")\n\n\ndef _scan_stream(stream, size, *, expected_size, expected_sha256, expected_frames,\n                 expected_step_delta, expected_time_delta_ps):\n    """Private pure core used by both path validation and deterministic tests."""\n    _exact_int(size, "xtc_size")\n    _exact_int(expected_size, "expected_xtc_size", positive=True)\n    _require(size == expected_size, "xtc_size_ne_expected")\n    _require(_is_sha(expected_sha256), "expected_xtc_sha256_invalid")\n    _exact_int(expected_frames, "expected_frames", positive=True)\n    _exact_int(expected_step_delta, "expected_step_delta", positive=True)\n    cadence = _finite_number(expected_time_delta_ps, "expected_time_delta_ps", positive=True)\n\n    reader = _HashedReader(stream, size)\n    frame_index = 0\n    natoms_fixed = None\n    first_step = first_time = last_step = last_time = None\n    grid_hasher = hashlib.sha256()\n    while True:\n        magic_raw = reader.read_magic_or_eof()\n        if magic_raw is None:\n            break\n        magic = struct.unpack(">i", magic_raw)[0]\n        _require(magic == XTC_MAGIC, "xtc_magic_ne_1995:%d" % frame_index)\n        natoms = struct.unpack(">i", reader.read_exact(4, "natoms"))[0]\n        step = struct.unpack(">i", reader.read_exact(4, "step"))[0]\n        time_ps = struct.unpack(">f", reader.read_exact(4, "time"))[0]\n        box = struct.unpack(">9f", reader.read_exact(36, "box"))\n        _require(natoms > 0, "xtc_natoms_not_positive:%d" % frame_index)\n        if natoms_fixed is None:\n            natoms_fixed = natoms\n        _require(natoms == natoms_fixed, "xtc_natoms_drift:%d" % frame_index)\n        _require(math.isfinite(time_ps), "xtc_time_not_finite:%d" % frame_index)\n        _require(all(math.isfinite(value) for value in box),\n                 "xtc_box_not_finite:%d" % frame_index)\n        expected_step = frame_index * expected_step_delta\n        expected_time = frame_index * cadence\n        _require(step == expected_step, "xtc_step_grid_ne_expected:%d:%d/%d" %\n                 (frame_index, step, expected_step))\n        _require(time_ps == expected_time, "xtc_time_grid_ne_expected:%d:%.9g/%.9g" %\n                 (frame_index, time_ps, expected_time))\n\n        coordinate_count = struct.unpack(">i", reader.read_exact(4, "coordinate_count"))[0]\n        _require(coordinate_count == natoms,\n                 "xtc_coordinate_count_ne_natoms:%d" % frame_index)\n        if coordinate_count <= 9:\n            coords = struct.unpack(">%df" % (3 * coordinate_count),\n                                   reader.read_exact(12 * coordinate_count, "coordinates"))\n            _require(all(math.isfinite(value) for value in coords),\n                     "xtc_coordinate_not_finite:%d" % frame_index)\n        else:\n            precision = struct.unpack(">f", reader.read_exact(4, "precision"))[0]\n            _require(math.isfinite(precision) and precision > 0,\n                     "xtc_precision_not_finite_positive:%d" % frame_index)\n            reader.read_exact(24, "minmax_ints")\n            smallidx = struct.unpack(">i", reader.read_exact(4, "smallidx"))[0]\n            _require(smallidx >= 0, "xtc_smallidx_negative:%d" % frame_index)\n            compressed_size = struct.unpack(">i", reader.read_exact(4, "compressed_size"))[0]\n            _require(compressed_size > 0, "xtc_compressed_size_not_positive:%d" % frame_index)\n            padded = (compressed_size + 3) & ~3\n            reader.read_exact(padded, "compressed_payload")\n\n        if frame_index == 0:\n            first_step, first_time = step, time_ps\n        last_step, last_time = step, time_ps\n        grid_hasher.update(struct.pack(">qii f", frame_index, natoms, step, time_ps))\n        frame_index += 1\n\n    _require(reader.offset == size, "xtc_scan_end_offset_ne_file_size")\n    _require(frame_index == expected_frames,\n             "xtc_frame_count_ne_expected:%d/%d" % (frame_index, expected_frames))\n    observed_sha = reader.hasher.hexdigest()\n    _require(observed_sha == expected_sha256, "xtc_sha256_ne_expected")\n    return {"schema": SCAN_SCHEMA, "file_size": size, "file_sha256": observed_sha,\n            "frames": frame_index, "natoms": natoms_fixed,\n            "first_step": first_step, "last_step": last_step,\n            "first_time_ps": first_time, "last_time_ps": last_time,\n            "step_delta": expected_step_delta, "time_delta_ps": cadence,\n            "end_offset": reader.offset, "header_grid_digest": grid_hasher.hexdigest()}\n\n\ndef _scan_bytes(raw, **expected):\n    _require(isinstance(raw, (bytes, bytearray)), "xtc_bytes_not_bytes")\n    return _scan_stream(io.BytesIO(bytes(raw)), len(raw), **expected)\n\n\ndef _parse_check_text(text, scan, *, expected_frames, expected_time_delta_ps):\n    _require(isinstance(text, str) and text, "gmx_check_text_empty")\n    normalized = text.replace("\\r", "\\n")\n    readings = [(int(index), float(time_ps)) for index, time_ps in _READING_RE.findall(normalized)]\n    _require(readings, "gmx_check_reading_rows_empty")\n    _require(readings[0] == (0, 0.0), "gmx_check_first_reading_ne_zero")\n    _require(all(b[0] > a[0] for a, b in zip(readings, readings[1:])),\n             "gmx_check_reading_frames_not_strict_increasing")\n    cadence = float(expected_time_delta_ps)\n    for index, time_ps in readings:\n        _require(index < expected_frames and time_ps == index * cadence,\n                 "gmx_check_progress_row_ne_grid:%d" % index)\n    _require(readings[-1] == (expected_frames - 1, (expected_frames - 1) * cadence),\n             "gmx_check_last_reading_ne_expected")\n\n    last_rows = [(int(index), float(time_ps)) for index, time_ps in _LAST_RE.findall(normalized)]\n    _require(len(last_rows) == 1, "gmx_check_last_frame_ne_exactly_one")\n    _require(last_rows[0] == readings[-1], "gmx_check_last_frame_ne_last_reading")\n    atom_rows = [int(value) for value in _ATOM_RE.findall(normalized)]\n    _require(atom_rows == [scan["natoms"]], "gmx_check_atom_count_ne_scan")\n\n    summary = {}\n    for role, frames, timestep in _SUMMARY_RE.findall(normalized):\n        _require(role not in summary, "gmx_check_summary_duplicate:%s" % role)\n        summary[role] = {"frames": int(frames), "timestep_ps": float(timestep)}\n    _require(set(summary) == {"Step", "Time", "Coords", "Box"},\n             "gmx_check_summary_roles_ne_exact")\n    for role, row in summary.items():\n        _require(row == {"frames": expected_frames, "timestep_ps": cadence},\n                 "gmx_check_summary_ne_expected:%s" % role)\n    return {"progress_rows": len(readings),\n            "first_progress": {"frame": readings[0][0], "time_ps": readings[0][1]},\n            "last_progress": {"frame": readings[-1][0], "time_ps": readings[-1][1]},\n            "last_frame": {"frame": last_rows[0][0], "time_ps": last_rows[0][1]},\n            "summary": summary}\n\n\ndef _validate_check_capture(capture, scan, *, expected_argv, expected_frames,\n                            expected_time_delta_ps):\n    _require(isinstance(capture, dict), "gmx_check_capture_not_map")\n    argv = capture.get("argv")\n    _require(argv == list(expected_argv), "gmx_check_argv_ne_expected")\n    _require(type(capture.get("rc")) is int and capture["rc"] == 0, "gmx_check_rc_ne_zero")\n    stdout = capture.get("raw_stdout_text", capture.get("stdout_text"))\n    stderr = capture.get("raw_stderr_text", "")\n    _require(isinstance(stdout, str) and isinstance(stderr, str), "gmx_check_raw_text_not_str")\n    if "raw_stdout_sha256" in capture:\n        _require(capture["raw_stdout_sha256"] == _sha(stdout.encode("utf-8")),\n                 "gmx_check_stdout_sha_ne")\n    if "raw_stderr_sha256" in capture:\n        _require(capture["raw_stderr_sha256"] == _sha(stderr.encode("utf-8")),\n                 "gmx_check_stderr_sha_ne")\n    parsed = _parse_check_text(stdout + "\\n" + stderr, scan,\n                               expected_frames=expected_frames,\n                               expected_time_delta_ps=expected_time_delta_ps)\n    return {"schema": CHECK_SCHEMA, "argv": list(argv), "rc": 0,\n            "raw_stdout_text": stdout, "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n            "raw_stderr_text": stderr, "raw_stderr_sha256": _sha(stderr.encode("utf-8")),\n            **parsed}\n\n\ndef _verify_bytes_and_capture(raw, capture, *, expected_relpath, expected_size,\n                              expected_sha256, expected_frames, expected_step_delta,\n                              expected_time_delta_ps, expected_argv):\n    scan = _scan_bytes(raw, expected_size=expected_size, expected_sha256=expected_sha256,\n                       expected_frames=expected_frames,\n                       expected_step_delta=expected_step_delta,\n                       expected_time_delta_ps=expected_time_delta_ps)\n    check = _validate_check_capture(capture, scan, expected_argv=expected_argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": expected_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames,\n                             "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef _canonical_absolute_file(path, where):\n    _require(isinstance(path, str) and path.startswith("/"), "%s_not_absolute" % where)\n    _require(path == os.path.realpath(path), "%s_not_canonical" % where)\n    try:\n        info = os.lstat(path)\n    except OSError as exc:\n        raise XtcPhysicalGridError("%s_missing:%s" % (where, exc)) from exc\n    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),\n             "%s_not_regular_nonsymlink" % where)\n    return info\n\n\ndef _scan_path(path, **expected):\n    info = _canonical_absolute_file(path, "xtc_path")\n    with open(path, "rb", buffering=1024 * 1024) as stream:\n        return _scan_stream(stream, info.st_size, **expected)\n\n\ndef capture_and_verify_xtc_grid(*, xtc_path, gmx_realpath, cwd, xtc_relpath, evidence_env,\n                                expected_size, expected_sha256, expected_frames,\n                                expected_step_delta, expected_time_delta_ps):\n    """Produce physical grid evidence using only bound paths and a fixed read-only command.\n\n    There is intentionally no runner, transcript, stdout, or times-text parameter.\n    """\n    _canonical_absolute_file(xtc_path, "xtc_path")\n    _canonical_absolute_file(gmx_realpath, "gmx_realpath")\n    _require(os.access(gmx_realpath, os.X_OK), "gmx_realpath_not_executable")\n    _require(isinstance(cwd, str) and cwd.startswith("/") and cwd == os.path.realpath(cwd)\n             and os.path.isdir(cwd) and not os.path.islink(cwd), "xtc_cwd_not_canonical_directory")\n    _require(isinstance(xtc_relpath, str) and xtc_relpath and not xtc_relpath.startswith("/")\n             and ".." not in xtc_relpath.split("/") and "\\\\" not in xtc_relpath,\n             "xtc_relpath_invalid")\n    _require(os.path.join(cwd, xtc_relpath) == xtc_path, "xtc_path_ne_cwd_relpath")\n    _require(isinstance(evidence_env, dict) and evidence_env\n             and all(isinstance(k, str) and k and isinstance(v, str)\n                     for k, v in evidence_env.items()), "evidence_env_invalid")\n    _require(evidence_env.get("GMX_MAXBACKUP") == "-1", "evidence_env_gmx_maxbackup_ne_minus_one")\n    argv = [gmx_realpath, "check", "-f", xtc_relpath]\n    try:\n        proc = subprocess.run(argv, cwd=cwd, env=dict(evidence_env), stdin=subprocess.DEVNULL,\n                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)\n    except OSError as exc:\n        raise XtcPhysicalGridError("gmx_check_launch_failed:%s" % exc) from exc\n    try:\n        stdout, stderr = proc.stdout.decode("utf-8"), proc.stderr.decode("utf-8")\n    except UnicodeDecodeError as exc:\n        raise XtcPhysicalGridError("gmx_check_output_not_utf8") from exc\n    scan = _scan_path(xtc_path, expected_size=expected_size, expected_sha256=expected_sha256,\n                      expected_frames=expected_frames, expected_step_delta=expected_step_delta,\n                      expected_time_delta_ps=expected_time_delta_ps)\n    capture = {"argv": argv, "rc": proc.returncode,\n               "raw_stdout_text": stdout, "raw_stderr_text": stderr,\n               "raw_stdout_sha256": _sha(stdout.encode("utf-8")),\n               "raw_stderr_sha256": _sha(stderr.encode("utf-8"))}\n    check = _validate_check_capture(capture, scan, expected_argv=argv,\n                                    expected_frames=expected_frames,\n                                    expected_time_delta_ps=expected_time_delta_ps)\n    evidence = {"schema": EVIDENCE_SCHEMA,\n                "artifact": {"relpath": xtc_relpath, "size": expected_size,\n                             "sha256": expected_sha256},\n                "expected": {"frames": expected_frames, "step_delta": expected_step_delta,\n                             "time_delta_ps": float(expected_time_delta_ps)},\n                "scan": scan, "gmx_check": check}\n    evidence["evidence_digest"] = _sha(_canonical(evidence))\n    return evidence\n\n\ndef validate_persisted_xtc_grid(*, xtc_path, evidence_path):\n    """Read an evidence file by path, then rehash and rescan its physical XTC."""\n    _canonical_absolute_file(evidence_path, "xtc_evidence_path")\n    with open(evidence_path, "rb") as stream:\n        raw_evidence = stream.read()\n    try:\n        evidence = json.loads(raw_evidence.decode("utf-8"))\n    except (UnicodeDecodeError, json.JSONDecodeError) as exc:\n        raise XtcPhysicalGridError("xtc_evidence_not_utf8_json") from exc\n    _require(_canonical(evidence) + b"\\n" == raw_evidence,\n             "xtc_evidence_not_canonical_plus_lf")\n    _require(isinstance(evidence, dict) and evidence.get("schema") == EVIDENCE_SCHEMA,\n             "xtc_evidence_schema_ne")\n    claimed = evidence.get("evidence_digest")\n    unsigned = {k: v for k, v in evidence.items() if k != "evidence_digest"}\n    _require(_is_sha(claimed) and claimed == _sha(_canonical(unsigned)), "xtc_evidence_digest_ne")\n    artifact, expected = evidence.get("artifact"), evidence.get("expected")\n    _require(isinstance(artifact, dict) and set(artifact) == {"relpath", "size", "sha256"},\n             "xtc_evidence_artifact_keys_ne")\n    _require(isinstance(expected, dict)\n             and set(expected) == {"frames", "step_delta", "time_delta_ps"},\n             "xtc_evidence_expected_keys_ne")\n    scan = _scan_path(xtc_path, expected_size=artifact["size"],\n                      expected_sha256=artifact["sha256"], expected_frames=expected["frames"],\n                      expected_step_delta=expected["step_delta"],\n                      expected_time_delta_ps=expected["time_delta_ps"])\n    _require(scan == evidence.get("scan"), "xtc_evidence_scan_ne_physical")\n    check = _validate_check_capture(evidence.get("gmx_check"), scan,\n                                    expected_argv=evidence["gmx_check"].get("argv", []),\n                                    expected_frames=expected["frames"],\n                                    expected_time_delta_ps=expected["time_delta_ps"])\n    _require(check == evidence.get("gmx_check"), "xtc_evidence_check_ne_validated")\n    return evidence\n\n\n__all__ = ["EVIDENCE_SCHEMA", "XtcPhysicalGridError", "capture_and_verify_xtc_grid",\n           "validate_persisted_xtc_grid"]\n'
SCANNER_SHA='521420be1e07c4136e92095c59857978171241f6c8a99eeca933ccd6bd9289b3'
KERNEL_SHA='c54821fad477b61fd335f9a70d34808b5b1c0ce4c30f806079242b24a67bf416'
DECLARATION_SHA='c9a14f77cf0fc16ed25388c421a4f623620475e32c6ad45fdee5f561c2108ab0'
DEFINITIONS_DECLARATION_SHA='745b124e2ccfe6b23aae9563acb51a42c95051aace55ea69751f794433ab1b31'
CANDIDATE_SHA='__FILLED_AT_EXECUTE__'
DEFINITIONS={'kind': 'second-paper exploratory readout of the low-concentration G4 A/OFF experiment (adapted-M3, KWW / WKW x 3 new common starts x A / OFF, 600 peptides, nominal 20 nm, 0.15 M NaCl, 350 ns); OFF = the two registered SC1-BB-BB-SC1 dihedrals of the sequence with k 75 -> 0; not formal science derivation; the judgement is the tables script', 'contact': 'cross-peptide aromatic side-chain site MIC distance <= 0.600 nm; dedup residue pair then peptide pair (09-10 declaration §2)', 'sites': 'adapted-M3 TRP SC1-SC5 (SC3 = zero-mass virtual site, kept in contact and geometry); two TRP per peptide (5,5); KWW W at residues 2,3, WKW W at 1,3; checked per run against the sha-bound PEP_0.itp (A or OFF ITP)', 'A_U_O_d': 'A = 2R/N, U = 2M/N (aromatic partner degree, = 2|E_A|/N), O = per-peptide overlap of the two TRP partner sets (empty union missing), d = distance of the two TRP site centres; the frozen kernel c54821fa', 'E_G': 'qualified association edges of the frozen first-paper graph at 0.600 nm (bead_disjoint_matching_ge_2, the selected rule of the M3 low 0.60 null); 2|E_G|/N = qualified association partner degree; frozen reconstruct_m3 + evaluate_graph_frame', 'largest_component': 'largest component size / N of the same frozen graph frame (lcc), and the winding state P per frame; per window and block: n, P_frames, lcc mean / median / min / max (the cross-layer gate formula)', 'partner_retention': "R_i(t,tau) = |N_i(t) & N_i(t+tau)| / |N_i(t)| from the frozen kernel's partner sets; empty initial set missing, later empty 0; per start the mean over peptides, then the equal-weight mean over valid starts; C_grid, R_shared and the four initial-partner strata computed by the inherited code", 'graph_binding': "per sequence (A and OFF share it): registry = stage2 native ITP + package A-arm ITP + the M3 FF of the v0_4 root; rule = the M3 low 0.60 null (per-sequence asset checks; context / evaluation digests == the first-paper low read's); topology = the native ITP; the run's own PEP_0.itp must carry the registry's atoms", 'frames': '1-ns grid 0.5..349.5 ns (350 frames), every frame enters; the 350 ns frame = QC only (XTC vs md.gro, <= 0.002 nm recorded)', 'windows': {'primary_ns': [50.5, 349.5], 'companion_ns': [0.5, 299.5], 'blocks': 6, 'block_frames': 50, 'retention_starts_ns': {'primary': [50.5, 249.5], 'companion': [0.5, 199.5]}, 'lags_ns': [1, 3, 10, 30, 100]}, 'aggregation': 'equal frame weight per window and block; blocks never reweight the window value', 'priority': 'nice -n 19 (+ ionice -c3 -t when present); single-threaded (OPENBLAS/OMP = 1); niceness >= 19 required; one process; one execution; first failure stops; no automatic retry; no remote writes'}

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

def current_niceness(): return os.nice(0)
def bind_launch():
    # G4 low A/OFF: A/Z layout (the launcher is listed by package/package_manifest.json; the root has common/); package manifest, launcher,
    # build receipt and launch terminal by the sha256 of their local copies; the terminal may be COMPLETE or STOP (OFF v4 rule); only the
    # terminal's passed runs are bound, in ORDER order (with several lanes a later run may finish first); every other run gets an upstream
    # status quoted from the bound records; claim, pass and fail records are unbound reads recorded by sha256
    root=Path(ROOT)
    pk,pkid=read_bound(root/"package/package_manifest.json",PACKAGE_MANIFEST_SHA); pkm=json.loads(pk)
    require(((pkm.get("files") or {}).get(LAUNCH_PY_NAME) or {}).get("sha256")==LAUNCH_PY_SHA, "package_manifest_launch_program_ne")
    _,lpid=read_bound(root/"package"/LAUNCH_PY_NAME,LAUNCH_PY_SHA)
    br,brid=read_bound(root/"receipts/build_receipt.json",BUILD_RECEIPT_SHA); brc=json.loads(br)
    require(brc.get("status")==BUILD_STATUS and brc.get("n_runs")==len(ORDER) and brc.get("package_manifest_sha256")==PACKAGE_MANIFEST_SHA
            and brc.get("candidate_sha256")==PREP_CANDIDATE_SHA, "build_receipt_ne")
    require(not os.path.lexists(root/"receipts/build_stop.json"), "build_stop_present")
    for b in BINDINGS:
        require(brc["md_tpr"].get(b["run"])=={"sha256":b["tpr"]["sha256"],"size":b["tpr"]["size"]}, "build_receipt_md_tpr_ne_binding:"+b["run"])
    cl,clid=read_small(root/"receipts/launch.claim.json"); claim=json.loads(cl)
    require(claim.get("schema")==CLAIM_SCHEMA and claim.get("host")==HOST and claim.get("package_manifest_sha256")==PACKAGE_MANIFEST_SHA
            and claim.get("build_receipt_sha256")==BUILD_RECEIPT_SHA and claim.get("order")==ORDER and claim.get("candidate_sha256")==PREP_CANDIDATE_SHA,
            "launch_claim_ne")
    lanes=claim.get("lanes")
    require(isinstance(lanes,list) and 1<=len(lanes)<=MAX_LANES and all(type(x) is int for x in lanes), "launch_claim_lanes_ne_plan")
    te,teid=read_bound(root/"receipts/launch_terminal.json",TERMINAL_SHA); term=json.loads(te); passed=term.get("passed") or []
    require(term.get("schema")==TERMINAL_SCHEMA and term.get("status") in TERMINAL_STATUSES and isinstance(passed,list) and len(passed)==len(set(passed))
            and set(passed)<=set(ORDER) and [b["run"] for b in BINDINGS]==[r for r in ORDER if r in passed], "launch_terminal_ne_bindings")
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
    launch={"package_manifest":pkid,"launch_program":lpid,"build_receipt":brid,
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
    mapping=None   # G4 low A/OFF: no B/S kernel (PHE three-bead ring template only); the return shape is kept
    natoms,gro_xyz=parse_gro_prefix(gro,bpp*N,lambda i:(template[i%bpp]["residue_name"],template[i%bpp]["bead_name"]))
    n_pep=gro_peptide_atoms(gro); require(n_pep==bpp*N, "gro_peptide_atoms_ne_N_copies:%d:%d"%(n_pep,bpp*N))
    xtc={"path":str(run/"md.xtc"),**pas["artefacts"]["md.xtc"]}
    p=Path(xtc["path"]); st=p.lstat(); require(p.is_file() and not p.is_symlink() and st.st_size==xtc["size"], "xtc_stat_ne_pass_record")
    check_xtc_header(p,st,natoms)
    select=np.array([bpp*m+i for m in range(N) for i in local],dtype=int)
    ident={"pass_record":pas["record"],"itp":iid,"tpr":tid,"gro":gid,"xtc":xtc}
    info={"n_molecules":N,"n_molecules_actual_gro":n_pep//bpp,"beads_per_peptide":bpp,"n_solute":bpp*N,"natoms":natoms,"site_counts":counts,
          "aromatic_residues":residues,"gro_composition_by_residue_name":gro_composition(gro)}
    return ident, info, select, gro_xyz, mapping

def load_frozen_graph_code(code):
    # first-paper package code, bytes unchanged: every file of the bound code list is size+sha256-checked here, then the frozen
    # reader's own bootstrap re-checks (read_bound) and imports it; any module loaded from the package root must be a checked file.
    # No .pyc is read (pycache_prefix points to a directory that does not exist) and none is written (-B / dont_write_bytecode).
    require(isinstance(code,list) and code and len({r["path"] for r in code})==len(code), "graph_code_list_invalid")
    sys.dont_write_bytecode=True; sys.pycache_prefix="/nonexistent/second_paper_xlayer_no_pycache"; before=set(sys.modules)
    for r in code:
        _,ident=read_bound(r["path"],r["sha256"]); require(ident["size"]==r["size"], "graph_code_size_ne:"+r["path"])
    entry=[r["path"] for r in code if Path(r["path"]).name=="first_paper_future_reader.py"]; require(len(entry)==1, "graph_code_reader_ne_1")
    if str(Path(entry[0]).parent) not in sys.path: sys.path.insert(0,str(Path(entry[0]).parent))
    import first_paper_future_reader as RD
    G=dict(RD.bootstrap({"code":code})); G["reader"]=RD
    verified={os.path.realpath(r["path"]) for r in code}; root=os.path.commonpath(sorted(verified))
    for name in sorted(set(sys.modules)-before):
        if sys.modules[name] is sys.modules.get("__main__"): continue   # the __mp_main__ alias of the running program itself
        f=getattr(sys.modules[name],"__file__",None)
        if f and os.path.realpath(f).startswith(root+os.sep): require(os.path.realpath(f) in verified, "unchecked_module_from_package_root:"+name)
    for k in ("reader","identity","mass","null","assoc","m2","gates","topology"):
        require(os.path.realpath(G[k].__file__) in verified, "graph_module_not_from_checked_code:"+k)
    require(G["m2"].A is G["assoc"] and G["assoc"].PRIMARY_RULE==RULE, "graph_rule_constant_ne")
    return G

def sequence_graph(G, seq, gi):
    # per sequence, shared by A and OFF (the two dihedral rows enter neither registry nor topology): registry from the stage2 native ITP
    # + the A-arm adapted ITP + the M3 FF of the first-paper package (frozen mass.build_registry_from_itp); the 0.60 rule from the M3 low
    # null by the frozen sequence_context, with the reader's per-sequence asset checks only (validate_null_binding :119-124; its cohort and
    # current-replicate box checks are per first-paper run and do not apply); topology from the native ITP (frozen derive_itp_topology);
    # the context / evaluation digests must equal those the first-paper low read recorded for these sequences
    RD=G["reader"]
    registry=G["mass"].build_registry_from_itp(gi["native_itp"],gi["adapted_itp"],gi["ff"],sequence=seq,model="M3",n_molecules=N,molecule_name="PEP_0")
    nc=json.loads(G["null"]._file_bytes(NULL_0_60["context"])); nr=json.loads(G["null"]._file_bytes(NULL_0_60["result"]))
    asset=(nc.get("assets") or {}).get(seq) or {}
    require(nc.get("physical_files_verified") is True and asset.get("registry_beads")==registry["beads"]
            and all((asset.get("itp") or {}).get(k)==gi["native_itp"][k] for k in ("size","sha256")), "null_0_60_asset_ne_sequence_registry:"+seq)
    sc=G["null"].sequence_context(nc,nr,seq,expected_pipeline="M3",expected_n_molecules=N,expected_cutoff_nm=.6)
    require(sc["selected_rule"]==RULE and sc["p_assoc_enabled"] is True and sc["status"]=="ESTIMABLE", "null_0_60_selected_rule_ne:"+str(sc["selected_rule"]))
    require(sc["context_digest"]==NULL_CONTEXT_DIGEST and sc["evaluation_digest"]==NULL_EVALUATION_DIGEST, "null_0_60_digest_ne_first_paper_low_read:"+seq)
    topology=G["topology"].derive_itp_topology(RD.read_bound(gi["native_itp"]),registry["beads"])
    graph={"registry":{k:registry[k] for k in ("beads","n_molecules","registry_digest","model_variant")},"rule":sc["selected_rule"],
           "nb":len(registry["beads"]),"topology":topology}
    ident={"sequence":seq,"selected_rule":sc["selected_rule"],"null_0_60":NULL_0_60,"null_context_digest":sc["context_digest"],
           "null_evaluation_digest":sc["evaluation_digest"],"registry_digest":registry["registry_digest"],"registry_sources":registry["sources"],
           "topology_bonded_edges":len(topology["bonded_edges"]),"topology_virtual_sites":len(topology["virtual_sites"]),
           "graph_code_root":PKG_ROOT,"graph_code_list_sha256":CODE_LIST_SHA}
    return graph, ident
def bind_graph(b, G, info, ident):
    # the run's own sha-bound PEP_0.itp (A or OFF) must carry the registry's atom rows, bead for bead
    graph,gident=sequence_graph(G,b["sequence"],GRAPH_INPUTS[b["sequence"]])
    itp,_=read_bound(Path(b["dir"])/"PEP_0.itp",b["itp"]["sha256"]); template=parse_itp_atoms(itp.decode("utf-8"))
    require(graph["nb"]==len(template)==info["beads_per_peptide"] and graph["registry"]["n_molecules"]==N
            and [(q["residue_index"],q["residue"],q["bead_name"]) for q in graph["registry"]["beads"]]
            ==[(t["residue_index"],t["residue_name"],t["bead_name"]) for t in template], "registry_ne_run_itp:"+b["run"])
    return graph, dict(gident, run_itp=ident["itp"])

def graph_frame_edges(G, graph, xyz, box):
    # E_G, P and the largest-component fraction of one frame from the frozen first-paper functions: the same calls, order and inputs
    # as first_paper_future_reader.measure_frame for the 0.60 branch (xyz = the whole decoded frame as float64, box = its 3x3 box)
    reg=graph["registry"]; nb=graph["nb"]
    if MODEL=="M2":
        m2=G["m2"]; box_matrix_nm=np.asarray(box,dtype=float); sp=np.asarray(xyz[:N*nb],dtype=float)
        # the frozen preparation steps of gate1b_late_marks_extract.classify_late_marks_frame up to build_association_frame, same order
        offdiag,lengths=m2.BD.check_box_frame(box_matrix_nm)
        wrapped,_=m2.BD.canonical_wrap(sp,lengths)
        contour=m2.E.contour_support_bound(int(nb),lengths)
        require(contour["cond1_intramolecular"] and contour["cond2_multiimage"], "m2_contour_support_domain_violated")
        ext=m2.BD.vectorized_extent(wrapped,N,nb,lengths); tie=m2.BD.frame_half_box_tie(wrapped,N,nb,lengths)
        require(m2.BD.classify_frame_support(offdiag,tie,float(ext.max()))==0, "m2_frame_outside_frozen_support")
        pc=m2.E.from_anchor_mic(wrapped,graph["molecule_ids"],box_matrix_nm); require(pc.is_usable(), "m2_periodic_coordinates_unusable")
        a=m2.A.build_association_frame(pc,graph["types"],graph["residues"],rule=graph["rule"],cutoff_nm=.6)
        require(a.get("status")=="ok", "m2_association_status_not_ok")
        edges=[(int(u),int(v)) for u,v,_ in a["association_edges"]]; P,lcc=int(a["P_assoc_raw"]),float(a["largest_frac"])
    else:
        gf=G["reader"].reconstruct_m3(xyz,box,reg,graph["topology"],G)
        a=G["null"].evaluate_graph_frame(gf,reg["beads"],graph["rule"],.6,prepared=G["null"].prepare_graph_frame(gf,.6))
        edges=[(int(e["u"][1:])-1,int(e["v"][1:])-1) for e in a["edges"]]; P,lcc=int(a["p_assoc"]),a["largest_n"]/reg["n_molecules"]
    E=set((min(u,v),max(u,v)) for u,v in edges)
    require(len(E)==len(edges) and all(0<=u<v<N for u,v in E), "E_G_pairs_not_unique_or_out_of_range")
    return P,lcc,E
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
def crosslayer_frame(coords, lengths, site_counts, kernel_result, E_G):
    R,E_A,part=site_partner_sets(coords,lengths,N,site_counts)
    require(R==kernel_result["residue_pair_count"] and len(E_A)==kernel_result["molecule_pair_count"], "E_A_ne_frozen_kernel_counts")
    union=np.array([len(a|b) for a,b in part],dtype=np.int64); inter=np.array([len(a&b) for a,b in part],dtype=np.int64); covered=union>0
    require(int(union.sum())==2*len(E_A) and int(covered.sum())==kernel_result["O_covered_peptides"], "partner_sets_ne_frozen_kernel")
    O=float(np.mean(inter[covered]/union[covered])) if covered.any() else None
    require(O==kernel_result["O_mean_covered_peptides"], "O_from_partner_sets_ne_frozen_kernel")
    dist=site_center_distances(coords,lengths,N,site_counts); d_all=float(np.mean(dist))
    require(d_all==kernel_result["distance_mean_nm"], "d_ne_frozen_kernel")
    s0=np.array([len(a)>0 for a,b in part]); s1=np.array([len(b)>0 for a,b in part]); both=s0&s1; none=~(s0|s1)
    same=np.array([a==b for a,b in part])&both; disjoint=np.array([not (a&b) for a,b in part])&both
    unp,par=np.flatnonzero(none),np.flatnonzero(~none)
    d_unp=float(np.mean(dist[unp])) if unp.size else None; d_par=float(np.mean(dist[par])) if par.size else None
    require(abs(((unp.size*d_unp) if unp.size else 0.0)+((par.size*d_par) if par.size else 0.0)-N*d_all)<=1e-9*N, "grouped_d_weighted_ne_all_peptide_d")
    nA,nG,I=len(E_A),len(E_G),len(E_A&E_G); nb2=int(both.sum())
    row={"E_A":nA,"E_G":nG,"I":I,"E_A_minus_E_G":nA-I,"E_G_minus_E_A":nG-I,"aromatic_partner_degree_2EA_over_N":2*nA/N,
         "association_partner_degree_2EG_over_N":2*nG/N,"I_over_E_A":I/nA if nA else None,"I_over_E_G":I/nG if nG else None,
         "n_both_sites":nb2,"n_one_site":int((s0^s1).sum()),"n_no_site":int(none.sum()),"n_both_identical":int(same.sum()),
         "n_both_disjoint":int(disjoint.sum()),"n_both_partial":nb2-int(same.sum())-int(disjoint.sum()),
         "d_all_nm":d_all,"d_unpartnered_nm":d_unp,"d_partnered_nm":d_par,"n_unpartnered":int(unp.size),"n_partnered":int(par.size)}
    return row,{"unpartnered":frozenset(unp.tolist()),"partnered":frozenset(par.tolist())}
def xsummarize(rows, groups):
    # note §0.3 per block / window: counts and fractions = equal-frame means; ratios and conditional fractions over their valid frames
    fm=lambda v: float(np.mean(v)) if v else None
    out={"n_frames":len(rows)}
    for k in ("E_A","E_G","I","E_A_minus_E_G","E_G_minus_E_A","aromatic_partner_degree_2EA_over_N","association_partner_degree_2EG_over_N"):
        out[k+"_frame_mean"]=fm([r[k] for r in rows])
    for k in ("E_A","E_G","I","E_A_minus_E_G","E_G_minus_E_A"): out[k+"_sum"]=int(sum(r[k] for r in rows))
    for name,den in (("I_over_E_A","E_A"),("I_over_E_G","E_G")):
        v=[r[name] for r in rows if r[name] is not None]; sn=sum(r["I"] for r in rows); sd=sum(r[den] for r in rows)
        out[name]={"main_frame_equal_mean":fm(v),"valid_frames":len(v),"zero_denominator_frames":len(rows)-len(v),
                   "companion_sum_I_over_sum_denominator":(sn/sd) if sd else None,"sum_I":int(sn),"sum_denominator":int(sd),
                   "missing_reason":None if v else "denominator_zero_in_every_frame"}
    for k in ("n_both_sites","n_one_site","n_no_site"):
        out[k.replace("n_","fraction_",1)+"_frame_mean"]=fm([r[k]/N for r in rows]); out[k+"_sum"]=int(sum(r[k] for r in rows))
    both=[r for r in rows if r["n_both_sites"]]
    for k in ("n_both_identical","n_both_partial","n_both_disjoint"):
        out[k.replace("n_","fraction_",1)+"_among_both"]={"frame_equal_mean":fm([r[k]/r["n_both_sites"] for r in both]),"valid_frames":len(both),
                                                         "missing_reason":None if both else "no_both_site_peptide_in_every_frame"}
        out[k+"_sum"]=int(sum(r[k] for r in rows))
    for g in ("unpartnered","partnered"):
        v=[r["d_%s_nm"%g] for r in rows if r["d_%s_nm"%g] is not None]
        out["d_group_"+g]={"d_mean_nm_frame_equal_mean":fm(v),"valid_frames":len(v),"missing_frames":len(rows)-len(v),
                           "member_count_frame_mean":fm([r["n_"+g] for r in rows]),"member_fraction_of_N_frame_mean":fm([r["n_"+g]/N for r in rows]),
                           "peptide_frames_total":int(sum(r["n_"+g] for r in rows)),"distinct_peptides":len(frozenset().union(*[q[g] for q in groups])),
                           "missing_reason":None if v else "no_member_in_every_frame"}
    out["d_all_nm_frame_mean"]=fm([r["d_all_nm"] for r in rows])
    return out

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

def summarize(rows):
    out=aggregate(rows); out["concentration_frame_mean_mM"]=float(np.mean([r["concentration_mM"] for r in rows])); return out

def window_layer(rows, start, stop):
    r=rows[start:stop]; require(len(r)==300, "window_frames_ne_300")
    return {"start_ns":r[0]["logical_time_ps"]/1000,"end_ns":r[-1]["logical_time_ps"]/1000,"run_mean":summarize(r),
            "blocks":[{"block_index":k,"start_ns":r[k*50]["logical_time_ps"]/1000,"end_ns":r[k*50+49]["logical_time_ps"]/1000,
                       **summarize(r[k*50:(k+1)*50])} for k in range(6)]}

def lsummarize(g):
    # the cross-layer read's per-window lcc / P aggregate (its regression gate's own formula), here per window and per block
    v=[q["lcc"] for q in g]
    return {"n":len(v),"P_frames":sum(q["P"] for q in g),"lcc_mean":sum(v)/len(v),"lcc_median":statistics.median(v),"lcc_min":min(v),"lcc_max":max(v)}
def decode_g4(xtc_path, expected, natoms_expected, select, site_counts, gro_xyz, n_solute, bpp, graph, G):
    require(len(select)==N*sum(site_counts) and n_solute==N*bpp and bpp==graph["nb"], "selection_ne_N")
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
    rows=[]; row_hash=hashlib.sha256(); header_hash=hashlib.sha256(); qc=None
    xrows=[]; xgroups=[]; gframes=[]; kus=[]; kss=[]; eas=[]; x_hash=hashlib.sha256(); tk=tg=tx=tp=0.0
    require(stable(xtc.stat())==stable(before),"xtc_changed_before_decode")
    with XTCFile(str(xtc),"r") as xdr:
      for frame in frames:
        xdr._bytes_seek(frame["byte_offset"]); data=xdr.read()
        require(data.step==frame["step"] and data.time==frame["time_ps"] and data.x.shape==(natoms_expected,3) and np.isfinite(data.x).all(), "decoded_frame_identity_ne")
        box=np.asarray(data.box,dtype=float); require(np.array_equal(box,np.array(frame["box"]).reshape(3,3)), "decoded_box_ne_header")
        lengths=np.diag(box); require(np.max(np.abs(box-np.diag(lengths)))<1e-12 and (lengths>1.2).all(), "box_not_orthorhombic")
        header_hash.update(canonical(frame)+b"\n")
        coords=np.asarray(data.x[select],dtype=float)
        t_=time.monotonic(); result=compute_sites_frame(coords,lengths,N,site_counts,0.600); tk+=time.monotonic()-t_
        if frame["frame_index"]==QC_FRAME:
            delta=np.asarray(data.x[:n_solute],dtype=float)-gro_xyz; delta-=lengths*np.round(delta/lengths)
            me=float(np.linalg.norm(delta,axis=1).max())
            qc={"frame_index":QC_FRAME,"time_ps":float(data.time),"gro_max_peptide_MIC_difference_nm":me,"agreement_within_0_002nm":me<=0.002,
                "gating":False,"metrics":result}
        else:
            row={"frame_index":frame["frame_index"],"logical_time_ps":frame["time_ps"],"concentration_mM":concentration_mM(N,lengths),
                 "decoded_site_xyz_f32le_sha256":hashlib.sha256(np.ascontiguousarray(data.x[select],dtype="<f4").tobytes()).hexdigest(),**result}
            rows.append(row); row_hash.update(canonical(row)+b"\n")
            # the same decoded frame: whole-frame float64 coordinates for the frozen graph path; partner sets checked against the kernel
            t_=time.monotonic(); P,lcc,E_G=graph_frame_edges(G,graph,np.asarray(data.x,dtype=float),box); tg+=time.monotonic()-t_
            t_=time.monotonic(); xrow,groups=crosslayer_frame(coords,lengths,site_counts,result,E_G); tx+=time.monotonic()-t_
            t_=time.monotonic(); ku,ks,nA=partner_keys_frame(coords,lengths,site_counts,result); tp+=time.monotonic()-t_
            g={"slot":len(gframes),"logical_time_ps":frame["time_ps"],"P":P,"lcc":lcc}
            xrows.append(xrow); xgroups.append(groups); gframes.append(g); kus.append(ku); kss.append(ks); eas.append(2*nA/N)
            x_hash.update(canonical(xrow)+b"\n"+canonical(g)+b"\n")
    require(stable(xtc.stat())==stable(before),"xtc_changed_during_sparse_decode")
    require(qc is not None and len(rows)==350 and [r["logical_time_ps"] for r in rows]==list(range(500,350000,1000))
            and len(xrows)==len(gframes)==len(kus)==len(kss)==350, "output_grid_ne")
    layers,xl,lc,ret,ea={},{},{},{},{}; t_=time.monotonic()
    for w,(a,z) in WINDOW_SLICES.items():
        layers[w]=window_layer(rows,a,z)
        xr,gp,gf=xrows[a:z],xgroups[a:z],gframes[a:z]
        span=[{"block_index":k,"start_ns":rows[a+k*50]["logical_time_ps"]/1000,"end_ns":rows[a+k*50+49]["logical_time_ps"]/1000} for k in range(6)]
        head={"start_ns":rows[a]["logical_time_ps"]/1000,"end_ns":rows[z-1]["logical_time_ps"]/1000}
        xl[w]={**head,"run_mean":xsummarize(xr,gp),"blocks":[{**span[k],**xsummarize(xr[k*50:(k+1)*50],gp[k*50:(k+1)*50])} for k in range(6)]}
        lc[w]={**head,"run_mean":lsummarize(gf),"blocks":[{**span[k],**lsummarize(gf[k*50:(k+1)*50])} for k in range(6)]}
        ret[w]=retention_window(kus[a:z],kss[a:z],[q["logical_time_ps"] for q in rows[a:z]])
        ea[w]=float(np.mean(eas[a:z]))
    tr=time.monotonic()-t_
    for w,(s0,s1) in WINDOW_NS.items():
        require((layers[w]["start_ns"],layers[w]["end_ns"])==(s0,s1) and (xl[w]["start_ns"],xl[w]["end_ns"])==(s0,s1)
                and [q["start_ns"] for q in layers[w]["blocks"]]==[s0+50*k for k in range(6)]==[q["start_ns"] for q in lc[w]["blocks"]]
                and ret[w]["start_ns_first"]==s0, "window_bounds_ne:"+w)
    x={"crosslayer":xl,"largest_component":lc,"retention":ret,"EA_degree":ea,"frame_digest":x_hash.hexdigest(),
       "timing":{"site_kernel_s":tk,"graph_s":tg,"crosslayer_s":tx,"partner_keys_s":tp,"retention_s":tr}}
    return scan, layers, qc, header_hash.hexdigest(), row_hash.hexdigest(), x

runtime={"python":sys.version.split()[0],"numpy":np.__version__,"scipy":scipy.__version__,"MDAnalysis":MDAnalysis.__version__}
host=socket.gethostname(); boot=boot_id()

niceness=current_niceness(); ionice=os.environ.get("P2_IONICE")
emit({"event":"READOUT_START","utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"node":NODE,"host":host,"boot_id":boot,"scope":SCOPE,
      "runtime":runtime,"niceness":niceness,"ionice":ionice,"scanner_sha256":SCANNER_SHA,"kernel_sha256":KERNEL_SHA,
      "declaration_sha256":DECLARATION_SHA,"definitions_declaration_sha256":DEFINITIONS_DECLARATION_SHA,"candidate_sha256":CANDIDATE_SHA,
      "definitions":DEFINITIONS,"n_planned_runs":len(BINDINGS),"graph_code_root":PKG_ROOT,"graph_code_list_sha256":CODE_LIST_SHA,
      "graph_code_files":len(CODE),"rule":RULE,"lags_ns":list(LAGS_NS),"n_starts":N_STARTS})
completed=0
try:
 require(host==HOST, "hostname_ne")
 require(niceness>=19, "not_lowest_cpu_priority:%d"%niceness)
 try: launch,passes=bind_launch()
 except Exception as exc: raise RuntimeError("launch_records_stop_before_any_decode:"+type(exc).__name__+":"+str(exc)) from None
 emit({"event":"LAUNCH_RECORDS_BOUND","launch":launch,"pass_records":{k:v["record"] for k,v in passes.items()},"upstream_status":launch["upstream_status"]})
 t0=time.monotonic()
 try: G=load_frozen_graph_code(CODE)
 except Exception as exc: raise RuntimeError("graph_code_stop_before_any_decode:"+type(exc).__name__+":"+str(exc)) from None
 code_wall=time.monotonic()-t0
 # one-shot node: bind EVERY run first (pass record, ITP/TPR/GRO by sha256, XTC lstat + 56-byte header, per-sequence graph objects, the
 # run's ITP against the registry) so that a binding failure stops before any decode
 bound=[]
 for b in BINDINGS:
    t0=time.monotonic(); cpu=time.process_time()
    try:
        ident,info,select,gro_xyz,_=bind_az_run(b,passes[b["run"]])
        graph,gident=bind_graph(b,G,info,ident)
    except Exception as exc: raise RuntimeError("binding_stop_before_any_decode:"+b["run"]+":"+type(exc).__name__+":"+str(exc)) from None
    bound.append((b,ident,info,select,gro_xyz,graph,gident,time.process_time()-cpu,time.monotonic()-t0))
 require(len(bound)==len(BINDINGS), "binding_count_ne")
 for b,ident,info,select,gro_xyz,graph,gident,bind_cpu,bind_wall in bound:
    t0=time.monotonic(); cpu=time.process_time(); pas=passes[b["run"]]
    emit({"event":"RUN_START","run":b["run"],"completed":completed})
    scan,layers,qc,hid,rid,x=decode_g4(ident["xtc"]["path"],ident["xtc"],info["natoms"],select,tuple(info["site_counts"]),gro_xyz,info["n_solute"],
                                       info["beads_per_peptide"],graph,G)
    timing={"graph_code_load_wall_seconds_node":code_wall,"bind_wall_seconds":bind_wall,"bind_cpu_seconds":bind_cpu,
            "decode_wall_seconds":time.monotonic()-t0,"site_kernel_seconds":x["timing"]["site_kernel_s"],"graph_step_seconds":x["timing"]["graph_s"],
            "crosslayer_bookkeeping_seconds":x["timing"]["crosslayer_s"],"partner_keys_seconds":x["timing"]["partner_keys_s"],
            "retention_seconds":x["timing"]["retention_s"],"run_cpu_seconds":bind_cpu+time.process_time()-cpu,"run_wall_seconds":bind_wall+time.monotonic()-t0}
    result={"run":b["run"],"sequence":b["sequence"],"arm":b["arm"],"replicate":b["replicate"],"common_id":b["common_id"],"model":MODEL_LABEL,
            "status":RESULT_STATUS,"source_identity":ident,
            "launch_pass":{"neighbour_list_md_log":pas["neighbour_list_md_log"],"wall_seconds":pas["wall_seconds"],"utc_end":pas["utc_end"]},
            "xtc_scan":{k:scan[k] for k in ("file_sha256","frames","natoms","header_grid_digest","first_step","first_time_ps","last_step","last_time_ps")},
            **info,"selected_time_grid":{"first_ps":500,"last_ps":349500,"stride_ps":1000,"n_analysis_frames":350,"n_qc_frames":1,"qc_ps":int(LAST_PS)},
            "frame_identity_digest":hid,"frame_result_digest":rid,"layers":layers,"final_xtc_vs_GRO_qc":qc,
            "crosslayer":x["crosslayer"],"largest_component":x["largest_component"],"crosslayer_frame_digest":x["frame_digest"],
            "partner_retention":x["retention"],"aromatic_partner_degree_2EA_over_N":x["EA_degree"],"first_paper_graph":gident,"timing":timing,
            "cpu_seconds":timing["run_cpu_seconds"],"wall_seconds":timing["run_wall_seconds"]}
    completed+=1; emit({"event":"RUN_READOUT_COMPLETE","result":result,"completed":completed})
 emit({"event":"ALL_COMPLETE","n_runs":completed,"wall_seconds":time.monotonic()-started,"utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"no_MD":True,"remote_writes":0})
except Exception as exc:
 emit({"event":"READOUT_STOP_NOT_PRODUCTION_FAILURE","completed":completed,"error":type(exc).__name__+":"+str(exc),"wall_seconds":time.monotonic()-started})

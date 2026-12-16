
import datetime, hashlib, json, os, re, socket, stat, subprocess, sys, time
sys.dont_write_bytecode = True
BINDING = {'root': '<node>/second_paper_scfix_phase_sensitivity_v0_2', 'host': '<node-host>', 'gmx': {'path': '<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/package/bin.AVX2_256/gmx', 'sha256': '41bd8ba63a4a3bed9e3b869751181e2c03e4660b5a0116775108c3f30d253580', 'size': 129600}, 'env': {'GMXLIB': '<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/package/share/gromacs/top', 'GMX_MAXBACKUP': '-1', 'LD_LIBRARY_PATH': '<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/package/lib.AVX2_256:<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/runtime-lib', 'PATH': '<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/package/bin.AVX2_256:/usr/bin:/bin'}, 'interpreter': '<node-conda>/bin/python3', 'nvidia_smi': '/usr/bin/nvidia-smi', 'claim': '<node>/.wp2_resource_epoch.claim', 'ntomp': 16, 'go_schema': 'second-paper-scfix-az-go-v0.1', 'ns_per_run': 350, 'schema': 'second-paper-scfix-az-build-binding-v0.2', 'build_go_relpath': 'go/AZ_BUILD_GO.json', 'disk_min_build': 200000000000, 'build_gpu_index': 0, 'monomer_em_mdp': '<node>/second_paper_scfix_phase_sensitivity_v0_2/package/mdp/shared/monomer_condition_em.mdp', 'em_mdp': '<node>/second_paper_scfix_phase_sensitivity_v0_2/package/mdp/shared/em.mdp', 'water_gro': '<node>/second_paper_scfix_phase_sensitivity_v0_2/package/inputs/packing/water.gro', 'copy_from_common': ['system.gro', 'topol.top', 'index.ndx', 'martini_v3.0.0.itp', 'martini_v3.0.0_ions_v1.itp', 'martini_v3.0.0_solvents_v1.itp'], 'commons': [{'id': 'KFF_saz1', 'sequence': 'KFF', 'replicate': 'saz1', 'config_relpath': 'config/KFF_saz1.json', 'insert_seed': 135951326, 'genion_seed': 1619459700, 'A_itp_sha256': '40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba'}, {'id': 'FKF_saz1', 'sequence': 'FKF', 'replicate': 'saz1', 'config_relpath': 'config/FKF_saz1.json', 'insert_seed': 485315408, 'genion_seed': 65838836, 'A_itp_sha256': 'c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844'}, {'id': 'FFK_saz1', 'sequence': 'FFK', 'replicate': 'saz1', 'config_relpath': 'config/FFK_saz1.json', 'insert_seed': 2058308838, 'genion_seed': 894087327, 'A_itp_sha256': '5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7'}, {'id': 'KFF_saz2', 'sequence': 'KFF', 'replicate': 'saz2', 'config_relpath': 'config/KFF_saz2.json', 'insert_seed': 286516741, 'genion_seed': 314239956, 'A_itp_sha256': '40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba'}, {'id': 'FKF_saz2', 'sequence': 'FKF', 'replicate': 'saz2', 'config_relpath': 'config/FKF_saz2.json', 'insert_seed': 803160255, 'genion_seed': 947087227, 'A_itp_sha256': 'c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844'}, {'id': 'FFK_saz2', 'sequence': 'FFK', 'replicate': 'saz2', 'config_relpath': 'config/FFK_saz2.json', 'insert_seed': 1922221013, 'genion_seed': 1203265224, 'A_itp_sha256': '5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7'}, {'id': 'KFF_saz3', 'sequence': 'KFF', 'replicate': 'saz3', 'config_relpath': 'config/KFF_saz3.json', 'insert_seed': 421516404, 'genion_seed': 1294341420, 'A_itp_sha256': '40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba'}, {'id': 'FKF_saz3', 'sequence': 'FKF', 'replicate': 'saz3', 'config_relpath': 'config/FKF_saz3.json', 'insert_seed': 1693372103, 'genion_seed': 1125720174, 'A_itp_sha256': 'c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844'}, {'id': 'FFK_saz3', 'sequence': 'FFK', 'replicate': 'saz3', 'config_relpath': 'config/FFK_saz3.json', 'insert_seed': 507453005, 'genion_seed': 1625930726, 'A_itp_sha256': '5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7'}], 'arms': [{'run_id': 'KFF_saz1_A', 'common_id': 'KFF_saz1', 'sequence': 'KFF', 'arm': 'A', 'itp_relpath': 'itp/KFF_A.itp', 'itp_sha256': '40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba', 'seeds': {'npt_ld_seed': 15074507, 'nvt_ld_seed': 1643311864, 'production_ld_seed': 712306056, 'velocity_seed': 1000524942}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/KFF_saz1_A/nvt.mdp', 'sha256': '89de01316c7fe8b812b6abef1e06c84bc8d50f7b9d14bcf1a3d1c6f389c597a8'}, 'npt': {'relpath': 'mdp/KFF_saz1_A/npt.mdp', 'sha256': '38c23a9416bc90d5cdba27a898287c0cc64fb03f4eb3831e90766341e7eafe94'}, 'production': {'relpath': 'mdp/KFF_saz1_A/production.mdp', 'sha256': 'ac6d932143bdc8f2009ba17e55ca0e37049f21f00d082b7b68198a64cc911d43'}}}, {'run_id': 'KFF_saz1_Z', 'common_id': 'KFF_saz1', 'sequence': 'KFF', 'arm': 'Z', 'itp_relpath': 'itp/KFF_Z.itp', 'itp_sha256': '5f7df569bbfdb439f2236cc0879c2ba3143ac4a5ceaf0e62380717b5e9fa5dbe', 'seeds': {'npt_ld_seed': 1280704337, 'nvt_ld_seed': 1126305178, 'production_ld_seed': 857073315, 'velocity_seed': 352957}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/KFF_saz1_Z/nvt.mdp', 'sha256': 'f8e4335a616cfa2c80e92cea5d6829b94ee8960d9a7db6c9c12a11c0c7c17d91'}, 'npt': {'relpath': 'mdp/KFF_saz1_Z/npt.mdp', 'sha256': 'f311aef0e483e7dfece53a12f5ed8f3e7febac0d5cdfae9565e000691d691847'}, 'production': {'relpath': 'mdp/KFF_saz1_Z/production.mdp', 'sha256': '425e902443016d1fb8bb6606f78fd041b7cc2dd6b5949ea32dcd0e57870f7406'}}}, {'run_id': 'FKF_saz1_A', 'common_id': 'FKF_saz1', 'sequence': 'FKF', 'arm': 'A', 'itp_relpath': 'itp/FKF_A.itp', 'itp_sha256': 'c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844', 'seeds': {'npt_ld_seed': 1962668957, 'nvt_ld_seed': 1800062157, 'production_ld_seed': 1536407922, 'velocity_seed': 2033103733}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FKF_saz1_A/nvt.mdp', 'sha256': 'dff793d5226afe9d58cd9b535f927f9ba0b9cb622e5c2fc1e0d5d4be75c53558'}, 'npt': {'relpath': 'mdp/FKF_saz1_A/npt.mdp', 'sha256': '02de55fb2b1f355c026f6f4ead8761a8e5b05ff42ff5f701df459a4c4bfbbc4d'}, 'production': {'relpath': 'mdp/FKF_saz1_A/production.mdp', 'sha256': '75122aee26e0408c6423f5b7b14914cbed993c4a36a2a59fac9876283458037f'}}}, {'run_id': 'FKF_saz1_Z', 'common_id': 'FKF_saz1', 'sequence': 'FKF', 'arm': 'Z', 'itp_relpath': 'itp/FKF_Z.itp', 'itp_sha256': '98fbf14623719003967a9a22662b375e5cba163800550ef6459d6ad70bc44f8c', 'seeds': {'npt_ld_seed': 1258331329, 'nvt_ld_seed': 304557726, 'production_ld_seed': 915540849, 'velocity_seed': 1012284421}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FKF_saz1_Z/nvt.mdp', 'sha256': '6e3c4208dfba564f6c7acf19dc3fefb05a36f7f7a9caf78e79bbe06e1a80e879'}, 'npt': {'relpath': 'mdp/FKF_saz1_Z/npt.mdp', 'sha256': 'cb0050acd237145e502d0f55e22142dae885f304169b525f4aed9e46a8de4b7c'}, 'production': {'relpath': 'mdp/FKF_saz1_Z/production.mdp', 'sha256': 'ed6544bcef6b252c4931e00134ed478267c0bbc287184fce41402046be465869'}}}, {'run_id': 'FFK_saz1_A', 'common_id': 'FFK_saz1', 'sequence': 'FFK', 'arm': 'A', 'itp_relpath': 'itp/FFK_A.itp', 'itp_sha256': '5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7', 'seeds': {'npt_ld_seed': 1097852386, 'nvt_ld_seed': 1010486440, 'production_ld_seed': 2092980808, 'velocity_seed': 1807475271}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FFK_saz1_A/nvt.mdp', 'sha256': '2f66a5eb5b6b02f6cd498c14caba1e428c1306a89d4348863d9ba6b9a43078be'}, 'npt': {'relpath': 'mdp/FFK_saz1_A/npt.mdp', 'sha256': 'e8c2681f154491f9d87dbeb407d75a7149e8c10d0e243203f9188d75745798c2'}, 'production': {'relpath': 'mdp/FFK_saz1_A/production.mdp', 'sha256': 'aa61e968a73abb8910eedc791dd9e4ab5ccc504be8f4d68fca2af96ab10b8275'}}}, {'run_id': 'FFK_saz1_Z', 'common_id': 'FFK_saz1', 'sequence': 'FFK', 'arm': 'Z', 'itp_relpath': 'itp/FFK_Z.itp', 'itp_sha256': '136273d1bbc76e1398fd7ae922a215e471929cb9c30ead85ff506a06ee6add09', 'seeds': {'npt_ld_seed': 199266041, 'nvt_ld_seed': 96259968, 'production_ld_seed': 145802192, 'velocity_seed': 480922804}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FFK_saz1_Z/nvt.mdp', 'sha256': 'e454bfff7ebfd773d98d70deba7bf5345dc69bbafe7ba16dfbaa244979c23018'}, 'npt': {'relpath': 'mdp/FFK_saz1_Z/npt.mdp', 'sha256': 'b4f61abcc2d26ee3912d3bd196877ca81bdf2be797ab46bb66b136d6d7bd2443'}, 'production': {'relpath': 'mdp/FFK_saz1_Z/production.mdp', 'sha256': '160665323368592933e5effb5fa455c85288b72aecf63f1df4ef445ff12b3ec7'}}}, {'run_id': 'KFF_saz2_A', 'common_id': 'KFF_saz2', 'sequence': 'KFF', 'arm': 'A', 'itp_relpath': 'itp/KFF_A.itp', 'itp_sha256': '40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba', 'seeds': {'npt_ld_seed': 1559092533, 'nvt_ld_seed': 1798339844, 'production_ld_seed': 365640818, 'velocity_seed': 1919876429}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/KFF_saz2_A/nvt.mdp', 'sha256': 'a960237bad927461138d09a7f68628aaa703d86770a9bdb9fece75289d33adf2'}, 'npt': {'relpath': 'mdp/KFF_saz2_A/npt.mdp', 'sha256': 'd0ac7336635f457946fcaf6bb0a74da0d743865c35052ea76a39cdf69d8ecdc8'}, 'production': {'relpath': 'mdp/KFF_saz2_A/production.mdp', 'sha256': 'a0439d21987e58020579c04c32f5fc3d91b9817678f2bbbf049f4cba256c47ec'}}}, {'run_id': 'KFF_saz2_Z', 'common_id': 'KFF_saz2', 'sequence': 'KFF', 'arm': 'Z', 'itp_relpath': 'itp/KFF_Z.itp', 'itp_sha256': '5f7df569bbfdb439f2236cc0879c2ba3143ac4a5ceaf0e62380717b5e9fa5dbe', 'seeds': {'npt_ld_seed': 1414501242, 'nvt_ld_seed': 56929914, 'production_ld_seed': 671196558, 'velocity_seed': 730403213}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/KFF_saz2_Z/nvt.mdp', 'sha256': 'efcd70d1018e5e75420b7155c54f1ad21136b0508febd6175141477db4fb588e'}, 'npt': {'relpath': 'mdp/KFF_saz2_Z/npt.mdp', 'sha256': '9dba1807cac108631d5b20daa09c6979fdfe3ef525adddaa71a08746872af8d7'}, 'production': {'relpath': 'mdp/KFF_saz2_Z/production.mdp', 'sha256': '0d90d697de376f7b8c5aca0e2a9a738d1ad45496da8475056126be3b0a830009'}}}, {'run_id': 'FKF_saz2_A', 'common_id': 'FKF_saz2', 'sequence': 'FKF', 'arm': 'A', 'itp_relpath': 'itp/FKF_A.itp', 'itp_sha256': 'c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844', 'seeds': {'npt_ld_seed': 1744297819, 'nvt_ld_seed': 1936960578, 'production_ld_seed': 404448407, 'velocity_seed': 448089391}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FKF_saz2_A/nvt.mdp', 'sha256': 'd14b94f9c6675136838fcd22f46d8e14b2fe985293701d90dfc97d9d37e8f20b'}, 'npt': {'relpath': 'mdp/FKF_saz2_A/npt.mdp', 'sha256': '3bbd9e9dc979e011cee694f198217cd8aaa685335c2f00d137607a713dcb9b68'}, 'production': {'relpath': 'mdp/FKF_saz2_A/production.mdp', 'sha256': 'f5fdf5ae4eab704afe5ad09f8f19596c2a150a546e912b83409986ae3ab79704'}}}, {'run_id': 'FKF_saz2_Z', 'common_id': 'FKF_saz2', 'sequence': 'FKF', 'arm': 'Z', 'itp_relpath': 'itp/FKF_Z.itp', 'itp_sha256': '98fbf14623719003967a9a22662b375e5cba163800550ef6459d6ad70bc44f8c', 'seeds': {'npt_ld_seed': 651365541, 'nvt_ld_seed': 1472757155, 'production_ld_seed': 1985471742, 'velocity_seed': 1700320399}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FKF_saz2_Z/nvt.mdp', 'sha256': 'c6c56d690b621a55c71569d12053f76d18072bdfbeac840842f66cbc60d0ea34'}, 'npt': {'relpath': 'mdp/FKF_saz2_Z/npt.mdp', 'sha256': '19c196f08e6dc0c95d646f10a7eef8bbc831e3a573952692d88691671df50395'}, 'production': {'relpath': 'mdp/FKF_saz2_Z/production.mdp', 'sha256': '5ad1fb8e689749709282a7210b3504953369cd0bd92f0a9c9ecd7b420e08a745'}}}, {'run_id': 'FFK_saz2_A', 'common_id': 'FFK_saz2', 'sequence': 'FFK', 'arm': 'A', 'itp_relpath': 'itp/FFK_A.itp', 'itp_sha256': '5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7', 'seeds': {'npt_ld_seed': 1089922941, 'nvt_ld_seed': 50299038, 'production_ld_seed': 766362249, 'velocity_seed': 384009737}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FFK_saz2_A/nvt.mdp', 'sha256': '27ee7e2629bc987a7d798dd03952b1f71d38ee901b88c02cf9db6cb270e13145'}, 'npt': {'relpath': 'mdp/FFK_saz2_A/npt.mdp', 'sha256': '52a6d4b00aa8114f73124f75a88c0890b66439a34ff1a6d5776b8ec1496afddc'}, 'production': {'relpath': 'mdp/FFK_saz2_A/production.mdp', 'sha256': 'cc38774f4ab56d4f1028b0b2adc02ed10ae67997207cbe41d9a67d86cdb91258'}}}, {'run_id': 'FFK_saz2_Z', 'common_id': 'FFK_saz2', 'sequence': 'FFK', 'arm': 'Z', 'itp_relpath': 'itp/FFK_Z.itp', 'itp_sha256': '136273d1bbc76e1398fd7ae922a215e471929cb9c30ead85ff506a06ee6add09', 'seeds': {'npt_ld_seed': 1745883689, 'nvt_ld_seed': 1052551830, 'production_ld_seed': 1161779775, 'velocity_seed': 125864753}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FFK_saz2_Z/nvt.mdp', 'sha256': '7954de7bcee41761b99d57f87e25c56ed61c19bc439960006477b61873642f29'}, 'npt': {'relpath': 'mdp/FFK_saz2_Z/npt.mdp', 'sha256': 'aea8f7cc9eaebed89114c79bb25ee6e24fce41a5556cb6c59a43ffdc7f2a6737'}, 'production': {'relpath': 'mdp/FFK_saz2_Z/production.mdp', 'sha256': '144039f18e2cba57184c2bcb5686e20df9d19ca5537c21ab392bffc231f99108'}}}, {'run_id': 'KFF_saz3_A', 'common_id': 'KFF_saz3', 'sequence': 'KFF', 'arm': 'A', 'itp_relpath': 'itp/KFF_A.itp', 'itp_sha256': '40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba', 'seeds': {'npt_ld_seed': 113303453, 'nvt_ld_seed': 1539454337, 'production_ld_seed': 780774241, 'velocity_seed': 997336902}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/KFF_saz3_A/nvt.mdp', 'sha256': '3e520639692b7daa1bd02e921e465e55d6d1ac71e1bbdd7b2e8f3f648ab52925'}, 'npt': {'relpath': 'mdp/KFF_saz3_A/npt.mdp', 'sha256': '71882d910935c72ce52a770a1692c113f679cdd964c391f51bb6cd348ab7305c'}, 'production': {'relpath': 'mdp/KFF_saz3_A/production.mdp', 'sha256': '459ae2be7188171fd6b37bc19460c2607f70cc21990bf5a5704cce42eaaab480'}}}, {'run_id': 'KFF_saz3_Z', 'common_id': 'KFF_saz3', 'sequence': 'KFF', 'arm': 'Z', 'itp_relpath': 'itp/KFF_Z.itp', 'itp_sha256': '5f7df569bbfdb439f2236cc0879c2ba3143ac4a5ceaf0e62380717b5e9fa5dbe', 'seeds': {'npt_ld_seed': 1874484456, 'nvt_ld_seed': 1918222892, 'production_ld_seed': 723567829, 'velocity_seed': 1474648578}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/KFF_saz3_Z/nvt.mdp', 'sha256': '64c4219a6213e58ac6abe04403bd1ea58d2e8f4a6634aa9d417614efe1c8dad4'}, 'npt': {'relpath': 'mdp/KFF_saz3_Z/npt.mdp', 'sha256': '6ff78920ac0058ec2f69f433e1d321ae58ad4aa276799ae986eba2046debb546'}, 'production': {'relpath': 'mdp/KFF_saz3_Z/production.mdp', 'sha256': '7f747bb54599682565d1395bf34dfd227a2374627cbde9839d8d735e56129277'}}}, {'run_id': 'FKF_saz3_A', 'common_id': 'FKF_saz3', 'sequence': 'FKF', 'arm': 'A', 'itp_relpath': 'itp/FKF_A.itp', 'itp_sha256': 'c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844', 'seeds': {'npt_ld_seed': 2053795608, 'nvt_ld_seed': 1381016906, 'production_ld_seed': 1324915661, 'velocity_seed': 2141807504}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FKF_saz3_A/nvt.mdp', 'sha256': '08672c46688dc1453c587f884c02e3413104d6ed42b4599d4d33ba9e662e688a'}, 'npt': {'relpath': 'mdp/FKF_saz3_A/npt.mdp', 'sha256': 'c3273384f9e74af1fba10eb7273ba255b0a6d1cf06a1bcc3ba740ab2cc35be3f'}, 'production': {'relpath': 'mdp/FKF_saz3_A/production.mdp', 'sha256': '7d684db83b900d25931e14fcc017b13f9c59225342fb8d8d789c4f9652210d9c'}}}, {'run_id': 'FKF_saz3_Z', 'common_id': 'FKF_saz3', 'sequence': 'FKF', 'arm': 'Z', 'itp_relpath': 'itp/FKF_Z.itp', 'itp_sha256': '98fbf14623719003967a9a22662b375e5cba163800550ef6459d6ad70bc44f8c', 'seeds': {'npt_ld_seed': 907582137, 'nvt_ld_seed': 846892727, 'production_ld_seed': 282106237, 'velocity_seed': 1522754903}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FKF_saz3_Z/nvt.mdp', 'sha256': '5a6729a7b86b27e38d32684d4eb928587985c68b422feaf6970b84ab19735b94'}, 'npt': {'relpath': 'mdp/FKF_saz3_Z/npt.mdp', 'sha256': 'e158b32e1931958ddfe03ac5e397206de2ee6638b04611e37239537d6e8d7b5f'}, 'production': {'relpath': 'mdp/FKF_saz3_Z/production.mdp', 'sha256': '9991194ee9508cd4fd112f12a00b8f7df1395c511a5e14e1bdaab573363c237a'}}}, {'run_id': 'FFK_saz3_A', 'common_id': 'FFK_saz3', 'sequence': 'FFK', 'arm': 'A', 'itp_relpath': 'itp/FFK_A.itp', 'itp_sha256': '5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7', 'seeds': {'npt_ld_seed': 320150374, 'nvt_ld_seed': 161586503, 'production_ld_seed': 12051828, 'velocity_seed': 994717657}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FFK_saz3_A/nvt.mdp', 'sha256': '26122478d77f392827970bf9b4dc6c885d07fa425b2b482295ac89f87c6620c8'}, 'npt': {'relpath': 'mdp/FFK_saz3_A/npt.mdp', 'sha256': '623c5978d49e995075959c43d7ba4b987aa2e30ddbd1db558f92712e8728da86'}, 'production': {'relpath': 'mdp/FFK_saz3_A/production.mdp', 'sha256': '445c56ac28d29be06ec46b89452113ad7043345e5354b9e074bd505e3312e203'}}}, {'run_id': 'FFK_saz3_Z', 'common_id': 'FFK_saz3', 'sequence': 'FFK', 'arm': 'Z', 'itp_relpath': 'itp/FFK_Z.itp', 'itp_sha256': '136273d1bbc76e1398fd7ae922a215e471929cb9c30ead85ff506a06ee6add09', 'seeds': {'npt_ld_seed': 812463411, 'nvt_ld_seed': 1661312506, 'production_ld_seed': 1974947585, 'velocity_seed': 692769379}, 'mdp': {'em': {'relpath': 'mdp/shared/em.mdp', 'sha256': '615fcc31638ce2685bff910ef56319617ef68b6acf3391756890d658b3284855'}, 'nvt': {'relpath': 'mdp/FFK_saz3_Z/nvt.mdp', 'sha256': 'ea6bbdd3514efc2deef03e7bf14e819eb5048424aa6a56acbaf695bf59b3ba2a'}, 'npt': {'relpath': 'mdp/FFK_saz3_Z/npt.mdp', 'sha256': 'd118514f6dd1d5e9c72fd986070402838ca7b87258c014aadccf0a93528c38d1'}, 'production': {'relpath': 'mdp/FFK_saz3_Z/production.mdp', 'sha256': '221efdd6c40e2a76a160b9591d72c17ee08f978e038db2e03e97f15d28b143c2'}}}], 'nsteps': 17500000, 'gate_module_sha256': {'M2_effective_topology_summary_20260907.py': '811ca0ccd66f00061d28e498389867b48e8bbd95c2560966ad19ef8f305893a8', 'M3_effective_topology_summary_20260907.py': '4e687ccdba988e2199eb2cd87f12e9665465f103e8575f107bfd08706252cc45', 'second_paper_scfix_phase_diagnostic_20260907.py': 'facfa9fa9b3fe800f6f8cc89fc538ac4dbd2e13e47a17403b48501a28a112f37'}, 'seed_ledger_digest': '33668885f8ef83308a567835d6f2aa91c39dafc804df8fe56549e1e5d110b229', 'allowed_differences': [{'item': 'scfix_phase_fields', 'where': 'topology block of em.tpr and md.tpr', 'what': '4 PDIHS fields per pair: phiA and phiB of the two scFix dihedrals (arm A original phases, arm Z 0.0)', 'check': 'frozen verify_topology per arm + frozen validate_zero_only (every other projected field equal)'}, {'item': 'random_seeds', 'where': 'ld-seed line of the em.tpr/md.tpr inputrec; ld-seed and gen-seed keys of the em/nvt/npt/production mdout', 'what': 'per-arm random seeds of seed_ledger.json (velocity, nvt/npt/production ld)', 'check': 'md.tpr ld-seed equals the ledger production_ld_seed; mdout differs in no other key'}, {'item': 'dump_header_buffer_size', 'where': "'buffer size' line of the gmx dump header (em.tpr and md.tpr)", 'what': "serialized TPR body size; Z's two zero-phase PDIHS rows share one merged parameter type", 'check': 'recorded per arm; present in both dumps or in neither'}, {'item': 'production_tpr_rlist', 'where': "inputrec line 'rlist' of the production md.tpr only", 'what': "grompp's automatic Verlet-buffer estimate for each arm's own post-NPT box (verlet-buffer-tolerance equal)", 'check': "ruling 2026-09-30a option A: only the inputrec 'rlist' line of the post-branch production md.tpr may differ between arms; both values must be finite and >= max(rvdw, rcoulomb) of the same arm, and |rlist_A - rlist_Z| <= 0.002 nm (engineering alert bound for this run, not a proven physical-equivalence threshold); otherwise STOP, never widened; em.tpr, common start, topology, MDP and mdout are not relaxed; recorded per arm with the TPR value, max(rvdw, rcoulomb) and grompp's auto-estimate lines (log path + sha); mdrun's actual neighbour-list settings are recorded from md.log at LAUNCH"}, {'item': 'md_tpr_initial_state', 'where': 'state section (box, x, v) of md.tpr', 'what': "post-branch prep outputs of each arm's own EM/NVT/NPT (design section 6 item 2; unchanged since v1)", 'check': 'recorded as state_equal; the em.tpr state must be equal'}], 'rlist_exemption': {'max_abs_delta_nm': '0.002', 'applies_to': "md.tpr inputrec line 'rlist' only", 'rule': "ruling 2026-09-30a option A: only the inputrec 'rlist' line of the post-branch production md.tpr may differ between arms; both values must be finite and >= max(rvdw, rcoulomb) of the same arm, and |rlist_A - rlist_Z| <= 0.002 nm (engineering alert bound for this run, not a proven physical-equivalence threshold); otherwise STOP, never widened; em.tpr, common start, topology, MDP and mdout are not relaxed"}}
ROOT = BINDING["root"]
PKG = ROOT + "/package"
RECEIPTS = ROOT + "/receipts"
LOGS = ROOT + "/logs"
GMX = BINDING["gmx"]["path"]
ENV = dict(BINDING["env"])
NVSMI = BINDING["nvidia_smi"]


class Stop(Exception):
    pass


def require(ok, msg):
    if not ok:
        raise Stop(msg)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def canonical(v):
    return json.dumps(v, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode("utf-8")


def read(path):
    st = os.lstat(path)
    require(stat.S_ISREG(st.st_mode), "not_regular_file:" + path)
    with open(path, "rb") as f:
        return f.read()


def file_sha(path):
    st = os.lstat(path)
    require(stat.S_ISREG(st.st_mode), "not_regular_file:" + path)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return {"size": st.st_size, "sha256": h.hexdigest()}


def write_once(path, raw, mode=0o444):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0), mode)
    try:
        view = memoryview(raw)
        while view:
            view = view[os.write(fd, view):]
        os.fsync(fd)
    finally:
        os.close(fd)
    require(read(path) == raw, "readback_ne:" + path)


def record(name, value):
    write_once(RECEIPTS + "/" + name, canonical(value) + b"\n")


def host_facts():
    facts = {"host": socket.gethostname(), "utc": utc(),
             "boot_id": open("/proc/sys/kernel/random/boot_id").read().strip()}
    require(facts["host"] == BINDING["host"], "host_ne_bound:" + facts["host"])
    raw = read(GMX)
    require(len(raw) == BINDING["gmx"]["size"] and sha(raw) == BINDING["gmx"]["sha256"], "gmx_identity_ne")
    return facts


def verify_package(self_name):
    manifest_raw = read(PKG + "/package_manifest.json")
    manifest = json.loads(manifest_raw)
    listed, relay = manifest["files"], {r["relpath"]: r for r in manifest["relay"]}
    actual = set()
    for base, dirs, names in os.walk(PKG):
        for n in dirs + names:
            p = os.path.join(base, n)
            require(not os.path.islink(p), "symlink_in_package:" + p)
        for n in names:
            actual.add(os.path.relpath(os.path.join(base, n), PKG))
    actual.discard("package_manifest.json")
    extra = sorted(actual - set(listed) - set(relay))
    require(not extra, "package_extra_files:" + ",".join(extra[:5]))
    for rel, row in sorted(listed.items()):
        got = file_sha(PKG + "/" + rel)
        require(got == {"size": row["size"], "sha256": row["sha256"]}, "package_file_ne:" + rel)
    for rel, row in sorted(relay.items()):
        require(os.path.lexists(PKG + "/" + rel), "relay_absent:" + rel)
        got = file_sha(PKG + "/" + rel)
        require(got == {"size": row["size"], "sha256": row["sha256"]}, "relay_file_ne:" + rel)
    require(self_name in listed and file_sha(os.path.realpath(sys.argv[0]))["sha256"] == listed[self_name]["sha256"],
            "running_program_ne_package_manifest")
    return sha(manifest_raw)


def load_go(relpath, scope, extra):
    go = json.loads(read(ROOT + "/" + relpath))
    require(go.get("schema") == BINDING["go_schema"] and go.get("scope") == scope and go.get("runs") == 18
            and go.get("ns_per_run") == BINDING["ns_per_run"], "go_identity_ne:" + relpath)
    require(isinstance(go.get("authorized_by"), str) and go["authorized_by"].strip(), "go_authorized_by_empty")
    for key, value in extra.items():
        require(go.get(key) == value, "go_field_ne:" + key)
    return go


def resources(disk_min):
    ps = subprocess.run(["ps", "-eo", "pid=,args="], capture_output=True, text=True, timeout=20)
    require(ps.returncode == 0, "ps_failed")
    mdrun = [l.strip() for l in ps.stdout.splitlines()
             if len(l.strip().split(None, 1)) == 2
             and re.search(r"(^|/)(gmx|gmx_mpi)\s+mdrun(\s|$)", l.strip().split(None, 1)[1])]
    require(not mdrun, "mdrun_already_running:" + ";".join(mdrun)[:300])
    gpus = subprocess.run([NVSMI, "--query-gpu=index,uuid,name", "--format=csv,noheader,nounits"],
                          capture_output=True, text=True, timeout=20)
    apps = subprocess.run([NVSMI, "--query-compute-apps=pid,gpu_uuid", "--format=csv,noheader,nounits"],
                          capture_output=True, text=True, timeout=20)
    require(gpus.returncode == 0 and apps.returncode == 0, "nvidia_smi_failed")
    require(not apps.stdout.strip(), "gpu_compute_apps_present:" + apps.stdout.strip()[:300])
    rows = [[x.strip() for x in l.split(",")] for l in gpus.stdout.splitlines() if l.strip()]
    require(rows and all(len(r) == 3 for r in rows), "gpu_list_unparsed")
    require(not os.path.lexists(BINDING["claim"]), "global_resource_claim_present")
    v = os.statvfs(ROOT)
    free = v.f_bavail * v.f_frsize
    require(free >= disk_min, "disk_free_lt_min:%d" % free)
    cpu_max = open("/sys/fs/cgroup/cpu.max").read().split()
    quota = None if cpu_max[0] == "max" else int(cpu_max[0]) / int(cpu_max[1])
    cores = quota if quota is not None else len(os.sched_getaffinity(0))
    require(cores >= BINDING["ntomp"], "cpu_quota_lt_ntomp:%s" % cores)
    return {"gpus": [{"index": int(r[0]), "uuid": r[1], "name": r[2]} for r in rows],
            "cpu_max": " ".join(cpu_max), "quota_cores": cores, "disk_free_bytes": free,
            "loadavg_informational": list(os.getloadavg())}

import math
from decimal import Decimal, InvalidOperation
SEED_LINE = re.compile(r"^\s*ld[-_]seed\s*=")
# Ruling 2026-09-30a option A: grompp derives the inputrec 'rlist' from verlet-buffer-tolerance and the box it is given,
# so the post-branch PRODUCTION md.tpr of the two arms (own post-NPT boxes) may differ in this one line, within
# BINDING["rlist_exemption"].  Never exempted in em.tpr, the common start, the topology or any MDP/mdout.
RLIST_LINE = re.compile(r"^\s*rlist\s*=")
GROMPP_RLIST = re.compile(r"Determining Verlet buffer for a tolerance|Calculated rlist for \d+x\d+ atom pair-list as"
                          r"|Set rlist, assuming \d+x\d+ atom pair-list, to|Note that mdrun will redetermine rlist")
# gmx dump header prints 'buffer size = <sizeOfTprBody>'; grompp merges Z's two identical zero-phase PDIHS rows into
# one parameter type (KFF: ntypes 62 -> 61), so the Z TPR body is always smaller.  Recorded per arm, then exempted.
BUFFER_LINE = re.compile(r"(?m)^[ \t]*buffer size[ \t]*=[ \t]*(-?\d+)[ \t]*\n")
PIN = ["-pin", "on", "-pinoffset", "0", "-pinstride", "1"]
ARMS = {a["run_id"]: a for a in BINDING["arms"]}


def topology_excerpt(raw):
    text = raw.decode("utf-8")
    starts = list(re.finditer(r"(?m)^topology:\s*$", text))
    if len(starts) != 1:
        raise ValueError("dump_topology_header_ne_one")
    start = starts[0].start()
    end = re.search(r"(?m)^(?:grp\[|(?:box|box_rel|boxv|x|v|f)\s*\()", text[start:])
    if end is None:
        raise ValueError("dump_topology_end_absent")
    result = text[start:start+end.start()]
    if not re.search(r"\bmoltype\s*\(", result):
        raise ValueError("dump_moltype_absent")
    return result


def run_cmd(logdir, index, name, argv, env, cwd, outputs, stdin_text=None):
    fo = os.open("%s/%02d_%s.stdout" % (logdir, index, name), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    fe = os.open("%s/%02d_%s.stderr" % (logdir, index, name), os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    t0 = time.monotonic()
    try:
        kw = {"cwd": cwd, "env": dict(env), "stdout": fo, "stderr": fe, "check": False}
        if stdin_text is None:
            kw["stdin"] = subprocess.DEVNULL
        else:
            kw["input"] = stdin_text.encode("utf-8")
        proc = subprocess.run(argv, **kw)
        os.fsync(fo)
        os.fsync(fe)
    finally:
        os.close(fo)
        os.close(fe)
    row = {"index": index, "name": name, "argv": argv, "cwd": cwd, "env": env, "stdin_text": stdin_text,
           "returncode": proc.returncode, "wall_seconds": time.monotonic() - t0}
    require(proc.returncode == 0, "command_rc_ne_0:%s:%s:%d" % (os.path.basename(cwd), name, proc.returncode))
    for o in outputs:
        p = os.path.join(cwd, o)
        require(os.path.isfile(p) and os.path.getsize(p) > 0, "expected_output_missing:%s:%s" % (name, o))
    return row


def common_start(c):
    wr = ROOT + "/common/" + c["id"]
    logdir = LOGS + "/" + c["id"]
    os.mkdir(wr, 0o755)
    os.mkdir(logdir, 0o755)
    cfg = PKG + "/" + c["config_relpath"]
    helper = PKG + "/bin/wp2_m3_prep_pack_v0_1.py"
    h = lambda mode: [BINDING["interpreter"], "-B", helper, mode, "--config", cfg,
                      "--insert-seed", str(c["insert_seed"]), "--genion-seed", str(c["genion_seed"])]
    cpu = dict(ENV, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1")
    # prep_source_package.render_subcommands rows 1-11 (:246-287), lane 0, paths bound to the package.
    cmds = [
        ("packing_prepare", h("prepare"), ENV, ("PEP_0.itp", "martini_v3.0.0.itp", "martini_v3.0.0_ions_v1.itp",
         "martini_v3.0.0_solvents_v1.itp", "monomer.top", "raw_cg_mono.pdb", "topol.top", "vdwradii.dat"), None),
        ("packing_editconf", [GMX, "editconf", "-f", "raw_cg_mono.pdb", "-o", "monomer_boxed.gro",
         "-box", "20.0", "20.0", "20.0", "-c"], ENV, ("monomer_boxed.gro",), None),
        ("packing_monomer_grompp", [GMX, "grompp", "-f", BINDING["monomer_em_mdp"], "-c", "monomer_boxed.gro",
         "-r", "monomer_boxed.gro", "-p", "monomer.top", "-po", "monomer_em_mdout.mdp", "-o", "monomer_em.tpr"],
         ENV, ("monomer_em.tpr", "monomer_em_mdout.mdp"), None),
        ("packing_monomer_mdrun", [GMX, "mdrun", "-deffnm", "monomer_em", "-s", "monomer_em.tpr", "-nb", "cpu",
         "-reprod", "-ntmpi", "1", "-ntomp", "1", *PIN], cpu,
         ("monomer_em.edr", "monomer_em.gro", "monomer_em.log", "monomer_em.trr"), None),
        ("packing_insert", [GMX, "insert-molecules", "-ci", "monomer_em.gro", "-nmol", "1200", "-box", "20.0",
         "20.0", "20.0", "-seed", str(c["insert_seed"]), "-scale", "1.0", "-radius", "0.21", "-o", "inserted.gro"],
         ENV, ("inserted.gro",), None),
        ("packing_solvate", [GMX, "solvate", "-cp", "inserted.gro", "-cs", BINDING["water_gro"], "-scale", "1.0",
         "-radius", "0.21", "-o", "solv.gro", "-p", "topol.top"], ENV, ("solv.gro", "topol.top"), None),
        ("packing_ions_grompp", [GMX, "grompp", "-f", BINDING["em_mdp"], "-c", "solv.gro", "-p", "topol.top",
         "-po", "ions_mdout.mdp", "-o", "ions.tpr"], ENV, ("ions.tpr", "ions_mdout.mdp"), None),
        ("packing_genion", [GMX, "genion", "-s", "ions.tpr", "-o", "ions.gro", "-p", "topol.top", "-pname", "NA",
         "-nname", "CL", "-neutral", "-conc", "0.15", "-seed", str(c["genion_seed"])], ENV, ("ions.gro",), "W\n"),
        ("packing_select", [GMX, "select", "-s", "ions.tpr", "-f", "ions.gro", "-on", "index.ndx", "-select",
         '"Solute" not resname W NA CL; "Solvent" resname W NA CL'], ENV, ("index.ndx",), None),
        ("packing_promote", h("promote"), ENV, ("system.gro",), None),
        ("packing_finalize", h("finalize"), ENV, ("packing_receipt.json",), None),
    ]
    rows = [run_cmd(logdir, i + 1, n, a, e, wr, o, s) for i, (n, a, e, o, s) in enumerate(cmds)]
    receipt_raw = read(wr + "/packing_receipt.json")
    receipt = json.loads(receipt_raw)
    require(receipt.get("status") == "M3_PREP_PACKING_PASS" and receipt.get("execution_run_id") == c["id"],
            "packing_receipt_status_ne")
    require(receipt["adapted_itp"]["sha256"] == c["A_itp_sha256"] == file_sha(wr + "/PEP_0.itp")["sha256"],
            "common_adapted_itp_ne_candidate_A")
    files = {n: file_sha(wr + "/" + n) for n in BINDING["copy_from_common"] + ["PEP_0.itp", "packing_receipt.json"]}
    return {"common_id": c["id"], "work_root": wr, "commands": rows, "files": files,
            "packing_receipt_digest": receipt["packing_receipt_digest"],
            "initial_coordinates": receipt["initial_coordinates"], "system_atoms": receipt["system_atoms"]}


def branch(a, common):
    rd = ROOT + "/runs/" + a["run_id"]
    logdir = LOGS + "/" + a["run_id"]
    os.mkdir(rd, 0o755)
    os.mkdir(logdir, 0o755)
    for name in BINDING["copy_from_common"]:
        raw = read(common["work_root"] + "/" + name)
        require(sha(raw) == common["files"][name]["sha256"], "common_file_changed:" + name)
        write_once(rd + "/" + name, raw, 0o644)
    itp = read(PKG + "/" + a["itp_relpath"])
    require(sha(itp) == a["itp_sha256"], "arm_itp_ne_candidate:" + a["run_id"])
    write_once(rd + "/PEP_0.itp", itp, 0o644)
    mdp = {}
    for phase, row in a["mdp"].items():
        path = PKG + "/" + row["relpath"]
        require(file_sha(path)["sha256"] == row["sha256"], "arm_mdp_ne:" + a["run_id"] + ":" + phase)
        mdp[phase] = path
    cpu = dict(ENV, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1")
    gpu = dict(ENV, CUDA_VISIBLE_DEVICES=str(BINDING["build_gpu_index"]), OMP_NUM_THREADS=str(BINDING["ntomp"]))
    gpu_run = lambda ph: [GMX, "mdrun", "-deffnm", ph, "-s", ph + ".tpr", "-nb", "gpu", "-bonded", "gpu", "-ntmpi",
                          "1", "-ntomp", str(BINDING["ntomp"]), "-gpu_id", "0", *PIN]
    # prep_source_package.render_subcommands rows 12-18 (:288-310); POSRES reference = this arm's own em.gro.
    cmds = [
        ("em_grompp", [GMX, "grompp", "-f", mdp["em"], "-c", "system.gro", "-p", "topol.top", "-po", "em_mdout.mdp",
         "-o", "em.tpr"], ENV, ("em.tpr", "em_mdout.mdp")),
        ("em_mdrun", [GMX, "mdrun", "-deffnm", "em", "-s", "em.tpr", "-nb", "cpu", "-reprod", "-ntmpi", "1", "-ntomp",
         "1"], cpu, ("em.edr", "em.gro", "em.log", "em.trr")),
        ("nvt_grompp", [GMX, "grompp", "-f", mdp["nvt"], "-c", "em.gro", "-r", "em.gro", "-n", "index.ndx", "-p",
         "topol.top", "-po", "nvt_mdout.mdp", "-o", "nvt.tpr"], ENV, ("nvt.tpr", "nvt_mdout.mdp")),
        ("nvt_mdrun", gpu_run("nvt"), gpu, ("nvt.cpt", "nvt.edr", "nvt.gro", "nvt.log", "nvt.xtc")),
        ("npt_grompp", [GMX, "grompp", "-f", mdp["npt"], "-c", "nvt.gro", "-r", "em.gro", "-t", "nvt.cpt", "-n",
         "index.ndx", "-p", "topol.top", "-po", "npt_mdout.mdp", "-o", "npt.tpr"], ENV, ("npt.tpr", "npt_mdout.mdp")),
        ("npt_mdrun", gpu_run("npt"), gpu, ("npt.cpt", "npt.edr", "npt.gro", "npt.log", "npt.xtc")),
        ("production_grompp", [GMX, "grompp", "-f", mdp["production"], "-c", "npt.gro", "-t", "npt.cpt", "-n",
         "index.ndx", "-p", "topol.top", "-po", "production_mdout.mdp", "-o", "md.tpr"], ENV,
         ("md.tpr", "production_mdout.mdp")),
    ]
    rows = [run_cmd(logdir, i + 1, n, argv, e, rd, o) for i, (n, argv, e, o) in enumerate(cmds)]
    files = {n: file_sha(rd + "/" + n) for n in ("PEP_0.itp", "em.tpr", "em.gro", "nvt.tpr", "npt.tpr", "npt.gro",
                                                   "md.tpr")}
    return {"run_id": a["run_id"], "run_dir": rd, "commands": rows, "files": files}


def mdp_values(raw):
    values = {}
    for line in raw.decode("utf-8").splitlines():
        body = line.split(";", 1)[0].strip()
        if not body:
            continue
        require("=" in body, "mdout_line_without_equals")
        k, v = (x.strip() for x in body.split("=", 1))
        k = k.lower().replace("_", "-")
        require(k not in values, "mdout_duplicate_key:" + k)
        values[k] = v
    return values


def gmx_dump(run_dir, tpr):
    proc = subprocess.run([GMX, "dump", "-s", tpr, "-param"], cwd=run_dir, env=dict(ENV), stdin=subprocess.DEVNULL,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=900)
    require(proc.returncode == 0, "gmx_dump_rc_ne_0:%s/%s" % (os.path.basename(run_dir), tpr))
    return proc.stdout


def split_dump(raw):
    text = raw.decode("utf-8")
    excerpt = topology_excerpt(raw)
    start = re.search(r"(?m)^topology:\s*$", text).start()
    require(text[start:start + len(excerpt)] == excerpt, "dump_excerpt_position_ne")
    rest = text[start + len(excerpt):]
    m = re.search(r"(?m)^(?:box|box_rel|boxv|pres_prev|svir_prev|fvir_prev|nosehoover_xi|x|v|f)\s*\(", rest)
    require(m is not None, "dump_state_section_absent")
    return text[:start], excerpt, rest[:m.start()], rest[m.start():]


def pre_diff(pa, pz, exempt=None):
    la, lz = pa.splitlines(), pz.splitlines()
    require(len(la) == len(lz) and la and lz, "pre_topology_line_count_ne")
    diffs = []
    for a, z in zip(la, lz):
        if a != z:
            if exempt is not None and exempt.match(a) and exempt.match(z):
                continue                  # production md.tpr 'rlist' only; bounded by production_rlist()
            require(SEED_LINE.match(a) and SEED_LINE.match(z), "pre_topology_field_ne:%s|%s" % (a.strip()[:90], z.strip()[:90]))
            diffs.append([a.strip(), z.strip()])
    return diffs


def pre_value(pre, key):
    found = re.findall(r"(?m)^\s*" + re.escape(key) + r"\s*=\s*(\S+)\s*$", pre)
    require(len(found) == 1, "pre_topology_key_not_once:" + key)
    return found[0]


def finite_value(pre, key, arm):
    text = pre_value(pre, key)
    try:
        value = Decimal(text)
    except InvalidOperation:
        raise Stop("md_tpr_%s_not_a_number:%s:%s" % (key, arm, text))
    require(value.is_finite() and math.isfinite(float(text)), "md_tpr_%s_not_finite:%s:%s" % (key, arm, text))
    return text, value


def production_rlist(pa, pz):
    """Ruling 30a: each rlist finite and >= max(rvdw, rcoulomb) of the same arm; |rlist_A - rlist_Z| <= bound; else STOP."""
    rule = BINDING["rlist_exemption"]
    bound = Decimal(rule["max_abs_delta_nm"])
    out, value = {}, {}
    for arm, pre in (("A", pa), ("Z", pz)):
        rl, rv, rc, vb = (finite_value(pre, k, arm) for k in ("rlist", "rvdw", "rcoulomb", "verlet-buffer-tolerance"))
        cutoff = max(rv[1], rc[1])
        require(rl[1] >= cutoff, "md_tpr_rlist_below_cutoff:%s:%s<%s" % (arm, rl[0], cutoff))
        value[arm] = rl[1]
        out[arm] = {"tpr_rlist_nm": rl[0], "rvdw_nm": rv[0], "rcoulomb_nm": rc[0], "max_rvdw_rcoulomb_nm": str(cutoff),
                    "verlet_buffer_tolerance": vb[0]}
    delta = abs(value["A"] - value["Z"])
    require(delta <= bound, "md_tpr_rlist_delta_gt_bound:%s>%s" % (delta, bound))
    require(not delta or all(Decimal(out[a]["verlet_buffer_tolerance"]) > 0 for a in ("A", "Z")),
            "md_tpr_rlist_differs_without_positive_verlet_buffer_tolerance")
    out.update({"abs_delta_nm": str(delta), "max_abs_delta_nm": rule["max_abs_delta_nm"], "differs": bool(delta),
                "rule": rule["rule"]})
    return out


def gate_modules():
    d = PKG + "/gate"
    if d not in sys.path:
        sys.path.insert(0, d)
    import M2_effective_topology_summary_20260907 as M2
    import M3_effective_topology_summary_20260907 as M3
    import second_paper_scfix_phase_diagnostic_20260907 as PD
    for mod, name in ((M2, "M2_effective_topology_summary_20260907.py"), (M3, "M3_effective_topology_summary_20260907.py"),
                      (PD, "second_paper_scfix_phase_diagnostic_20260907.py")):
        require(sha(read(mod.__file__)) == BINDING["gate_module_sha256"][name], "gate_module_ne:" + name)
    return M2, M3, PD


def projection(checked):
    content = checked["peptide_content"]
    return {"atoms": content["atoms"],
            "interactions": [{k: r[k] for k in ("atoms_1based", "family", "parameters")} for r in content["interactions"]],
            "exclusions": content["exclusions"], "named_LJ_matrix": checked["LJ_matrix_named"]}


def topology_pair(ea, ez, seq):
    M2, M3, PD = gate_modules()
    registry = json.loads(read(PKG + "/inputs/registry.json"))
    native = read(PKG + "/inputs/native_itp/%s.itp" % seq).decode("utf-8")
    zero = read(PKG + "/inputs/native_itp_zero_phase/%s.itp" % seq).decode("utf-8")
    ca = M3.verify_topology(ea, native, registry[seq]["beads"])
    cz = M3.verify_topology(ez, zero, registry[seq]["beads"])
    for key in ("molecule_counts", "natoms", "counts", "type_names", "LJ_matrix_named", "required_zero_nr"):
        require(ca[key] == cz[key], "topology_field_ne:" + key)
    require(ca["molecule_counts"].get("PEP_0") == 1200, "peptide_count_ne_1200")
    ma, mz = M2.parse_moltypes(ea), M2.parse_moltypes(ez)
    for name in ("W", "NA", "CL"):
        require(ma[name] == mz[name], "solvent_or_ion_moltype_ne:" + name)
    unchanged = PD.validate_zero_only(projection(ca), projection(cz), seq)
    phases = [[r["parameters"]["phiA"], r["parameters"]["phiB"]] for r in projection(ca)["interactions"]
              if r["family"] == "PDIHS"]
    return {"non_phase_projection_digest": unchanged, "A_phase_fields": phases, "Z_phase_fields": [["0.00000000e+00"] * 2] * 2,
            "phase_fields_changed": 4, "molecule_counts": ca["molecule_counts"], "natoms": ca["natoms"]}


def strip_buffer_size(raw):
    text = raw.decode("utf-8")
    found = BUFFER_LINE.findall(text)
    require(len(found) <= 1, "dump_buffer_size_line_gt_1")
    return BUFFER_LINE.sub("", text, count=1).encode("utf-8"), (int(found[0]) if found else None)


def compare_tpr_pair(raw_a, raw_z, seq, state_equal, production=False):
    body_a, buffer_a = strip_buffer_size(raw_a)
    body_z, buffer_z = strip_buffer_size(raw_z)
    require((buffer_a is None) == (buffer_z is None), "dump_buffer_size_presence_ne")
    pa, ea, ga, sa = split_dump(body_a)
    pz, ez, gz, sz = split_dump(body_z)
    seeds = pre_diff(pa, pz, RLIST_LINE if production else None)
    rlist = production_rlist(pa, pz) if production else None
    topo = topology_pair(ea, ez, seq)
    require(ga == gz, "dump_groups_section_ne")
    if state_equal:
        require(sa == sz, "dump_initial_state_ne")
    return {"pre_topology_seed_line_diffs": seeds, "topology": topo, "production_rlist": rlist,
            "header_buffer_size_exempt": {"A": buffer_a, "Z": buffer_z},
            "sha256": {"pre_A": sha(pa.encode()), "pre_Z": sha(pz.encode()), "excerpt_A": sha(ea.encode()),
                       "excerpt_Z": sha(ez.encode()), "groups": sha(ga.encode()), "state_A": sha(sa.encode()),
                       "state_Z": sha(sz.encode()), "dump_A": sha(raw_a), "dump_Z": sha(raw_z)},
            "state_equal": sa == sz, "state_equality_required": state_equal, "pre_A": pa, "pre_Z": pz}


def grompp_rlist_source(run_id, rows):
    """Where grompp states how it set rlist (Verlet-buffer auto-estimate); recorded with path/sha, not gated."""
    row = [r for r in rows if r["name"] == "production_grompp"]
    require(len(row) == 1, "production_grompp_row_ne_1:" + run_id)
    out = {}
    for stream in ("stdout", "stderr"):
        path = "%s/%s/%02d_production_grompp.%s" % (LOGS, run_id, row[0]["index"], stream)
        raw = read(path)
        out[stream] = {"path": path, "size": len(raw), "sha256": sha(raw),
                       "lines": [x.strip() for x in raw.decode("utf-8", "replace").splitlines() if GROMPP_RLIST.search(x)]}
    out["auto_estimate_lines_found"] = any(x.startswith("Set rlist, assuming") for s in ("stdout", "stderr")
                                           for x in out[s]["lines"])
    return out


def gate(c, arms):
    ra, rz = arms["A"]["run_dir"], arms["Z"]["run_dir"]
    out = {"common_id": c["id"], "sequence": c["sequence"], "mdout": {}}
    for ph in ("em", "nvt", "npt", "production"):
        da, dz = mdp_values(read(ra + "/%s_mdout.mdp" % ph)), mdp_values(read(rz + "/%s_mdout.mdp" % ph))
        require(set(da) == set(dz), "mdout_key_set_ne:" + ph)
        diff = sorted(k for k in da if da[k] != dz[k])
        require(set(diff) <= {"gen-seed", "ld-seed"}, "mdout_diff_outside_seeds:%s:%s" % (ph, ",".join(diff)))
        out["mdout"][ph] = {"differing_keys": diff}
    for tpr, state_equal in (("em.tpr", True), ("md.tpr", False)):
        res = compare_tpr_pair(gmx_dump(ra, tpr), gmx_dump(rz, tpr), c["sequence"], state_equal, tpr == "md.tpr")
        pre = {"A": res.pop("pre_A"), "Z": res.pop("pre_Z")}
        if tpr == "md.tpr":
            for arm in ("A", "Z"):
                a = ARMS[c["id"] + "_" + arm]
                require(pre_value(pre[arm], "nsteps") == str(BINDING["nsteps"])
                        and pre_value(pre[arm], "ld-seed") == str(a["seeds"]["production_ld_seed"]),
                        "md_tpr_nsteps_or_seed_ne:" + arm)
                res["production_rlist"][arm]["grompp_auto_estimate"] = grompp_rlist_source(a["run_id"],
                                                                                           arms[arm]["commands"])
        out[tpr] = res
    out["allowed_differences"] = BINDING["allowed_differences"]
    out["status"] = "PAIR_GATE_PASS_ALLOWED_DIFFERENCES_ONLY"
    return out


def main():
    try:
        facts = host_facts()
        require(os.path.realpath(ROOT) == ROOT and sorted(os.listdir(ROOT)) == ["go", "package"],
                "research_root_layout_ne_go_package_only")
        manifest_sha = verify_package("build_az.py")
        go = load_go(BINDING["build_go_relpath"], "build", {"package_manifest_sha256": manifest_sha})
        res = resources(BINDING["disk_min_build"])
        require(BINDING["build_gpu_index"] in [g["index"] for g in res["gpus"]], "build_gpu_index_absent")
    except Exception as exc:
        print(json.dumps({"event": "AZ_BUILD_REFUSED_NO_WRITES", "error": type(exc).__name__ + ":" + str(exc)}), flush=True)
        return 1
    for d in (RECEIPTS, LOGS, ROOT + "/common", ROOT + "/runs"):
        os.mkdir(d, 0o755)
    done = []
    try:
        record("build.claim.json", {"schema": "second-paper-scfix-az-build-claim-v0.1", **facts,
                                    "package_manifest_sha256": manifest_sha, "go_sha256": sha(read(ROOT + "/" + BINDING["build_go_relpath"])),
                                    "resources": res, "pid": os.getpid()})
        pairs, md = [], {}
        for c in BINDING["commons"]:
            common = common_start(c)
            record("common_%s.json" % c["id"], common)
            done.append(c["id"])
            arms = {}
            for arm in ("A", "Z"):
                a = ARMS[c["id"] + "_" + arm]
                arms[arm] = branch(a, common)
                record("branch_%s.json" % a["run_id"], arms[arm])
                md[a["run_id"]] = arms[arm]["files"]["md.tpr"]
                done.append(a["run_id"])
            g = gate(c, arms)
            record("gate_%s.json" % c["id"], g)
            pr = g["md.tpr"]["production_rlist"]
            pairs.append({"common_id": c["id"], "gate_sha256": sha(read(RECEIPTS + "/gate_%s.json" % c["id"])),
                          "production_rlist_nm": {"A": pr["A"]["tpr_rlist_nm"], "Z": pr["Z"]["tpr_rlist_nm"],
                                                  "abs_delta": pr["abs_delta_nm"]}})
            done.append("gate_" + c["id"])
        record("build_receipt.json", {"schema": "second-paper-scfix-az-build-receipt-v0.2",
                                      "status": "AZ_BUILD_PASS_NOT_MD_AUTH", "utc": utc(),
                                      "package_manifest_sha256": manifest_sha, "md_tpr": md, "pairs": pairs,
                                      "n_runs": len(md), "n_pairs": len(pairs),
                                      "allowed_differences": BINDING["allowed_differences"]})
        print(json.dumps({"event": "AZ_BUILD_PASS", "build_receipt_sha256": sha(read(RECEIPTS + "/build_receipt.json"))}), flush=True)
        return 0
    except Exception as exc:
        stop = {"schema": "second-paper-scfix-az-build-stop-v0.1", "status": "AZ_BUILD_STOP_NOT_PRODUCTION_FAILURE",
                "error": type(exc).__name__ + ":" + str(exc), "utc": utc(), "completed": done,
                "discipline": "no cleanup, no retry; raw streams kept under logs/"}
        try:
            record("build_stop.json", stop)
        finally:
            print(json.dumps(stop), flush=True)
        return 2


if __name__ == "__main__":
    sys.exit(main())

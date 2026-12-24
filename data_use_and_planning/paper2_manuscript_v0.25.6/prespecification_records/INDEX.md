# Prespecification records

The archive distinguishes plans and locks preceding the relevant readout, later rulings, and an unexecuted signal calculation. SHA-256 digests identify the archived contents; they are not independent timestamps.

**Status of this folder.** Internal working records of the study, not a public preregistration. Most records were written in Chinese and contain role names and scheduling details of the study. The files in [files/](files/) are English translations in which machine paths were replaced by placeholders (see the `README.md` at the top level of the repository); the original-language records are not distributed. Each table gives two digests: that of the original record, which identifies the record in the index of the manuscript, and that of the released file. Where a released record quotes the digest of another record of this folder, the quoted digest is that of the released file, so the links between records listed at the end hold for the released files as they did for the originals. `IDENTITY_MAP.tsv` at the top level lists both digests of every released file that differs from its original.

**What ‘prespecified’ covers.** A fixes the direction response of the first pair. B fixes the joint-use endpoint of the second pair and its between-configuration contrast D. B2 separately specifies the per-opportunity biased-side quantity S and the tolerance rule for the difference in its response between configurations. This exception does not extend to the other per-opportunity table rows. The second pair's difference between sides, partner totals, mean-map reconstruction and intervals added to Table S8 are descriptive or retrospective. C1–C6 concern analyses specified after a primary result was known but before their own readout; C7 is explicitly a post-release ruling. D1 is a preread feasibility plan, not a measured scalar coupling.

**Recovered chronology.** For the unrestrained WFD/WDF test, model submission (09:12:22 UTC, 14 November 2026) preceded scientific locking, not scientific readout. The jobs were still pending at the 12:30 check. E2/E3 record the lock and registration at 12:31 UTC; the AA readout was accepted on 19 November. For the CG sequence test, F2 records the two directions before any new MD (19:00 UTC, 8 November 2026); a submission record is dated 9 November and the acceptance receipt, 10 November. This is prospective testing of directions derived from existing observations.


## A. WFD/WDF component intervention (first pair)

| Record | What it fixed | Used in | Time (UTC) | SHA-256 of the original record | SHA-256 of the released file |
|---|---|---|---|---|---|
| [A1_design](files/A1_design.md) | Design of the near/separated bias: systems, walls, windows, counts and denominators, the geometry criterion, the main comparisons of the strict-dual direction and of the gap between configurations. | Main text, first two Results sections on the bias; SI Sections S4, S5. | 2026-11-21T05:22Z (file time) | `afd3132d85913dee751303f8b2c1341ee572a2c250dfa7c47d99d6e54d1cb7f7` | `ee5d9bd7d2e4712f98972088228be7e468d9f8c2afc5215765bc1a1e2be1a497` |
| [A2_science_lock](files/A2_science_lock.json) | Freeze of that design by its digest. States that no production restrained run existed at freezing and lists what earlier data had been seen. | ‘Prespecified’ for the WFD/WDF direction response (Table 3, mark ‡). | 2026-11-21T05:22:38Z (stated in the record) | `a9e5017114dcc5d11eb293c778c50d59c40142beed9729b6aab82275cde364a5` | `274acad8f050c62452e06d3ec1a427503d004c735a6995da5e7bbaee2195893b` |
| [A3_reader_registration](files/A3_reader_registration.json) | Digests of the reading programs registered against the science lock, and the fixed order: technical acceptance, raw post-read, geometry, then direction and statistics. | SI Section S4. | 2026-11-21T05:22:57Z (stated in the record) | `a5847d62087cfdbbb101446fbf3419e548eb505f8aece18372e5ed246f7a166a` | `5fcecf26934310f5facf596d7da429860c0c9760178f34fd7f20eaccc7c7ef17` |
| [A4_freeze_note](files/A4_freeze_note.md) | Narrative freeze note accompanying A2. | As A2. | 2026-11-21T05:22Z (file time) | `59184741981fd12d7c9f556f1e895058aa39bc0604ff7134e825dd8c131f7008` | `a8836ee9031db6eb5c3447d95ac5cb13bf2826652530bbe2b294081c50459a6c` |

## B. KWW/WKW component intervention (second pair)

| Record | What it fixed | Used in | Time (UTC) | SHA-256 of the original record | SHA-256 of the released file |
|---|---|---|---|---|---|
| [B1_preread_note](files/B1_preread_note.md) | Questions, the primary quantity (joint share M), windows, tolerance bands and classification rule. | ‘Prespecified endpoint’ for KWW/WKW joint use (Table 3, mark †); SI Section S17. | 2026-11-30T06:42Z (file time) | `9b529e6ecc1c2db51d48728c3d5128db0c5e860cb546d092199ea49c5b513612` | `00de0636050fa17178de26496b64d60d8e11fd7e561cb24f7081218edd467752` |
| [B2_two_configuration_addendum](files/B2_two_configuration_addendum.md) | The between-configuration comparison D, the per-opportunity quantity S and their bands. | SI Table S16 and the paragraph below it; Table 3, mark † on the per-possible-pair biased total. | 2026-11-30T06:42Z (file time) | `32a30e45f37ba7249e281d6ad84b8199723d92032d96d639fdc7438a7438bc2b` | `16605d6fa388d61eb7d9e3e32a805c79e06bca8e1aeffd25bc8572dc29bc6694` |
| [B3_bridge_supplement](files/B3_bridge_supplement.md) | Site masks, the six layout classes, the bridge fraction and R. Declared descriptive; shown whatever the direction. | Main-text definition of R; SI Sections S17 and S26. | 2026-11-30T06:42Z (file time) | `504a3780ae83ec4b456f46d795e3e160e9dfe0c928faa27c4dade725fc1e1efa` | `8d85c69b918433d444e61a5af916d3199cbfcdb7a26e9c1e6d22fd5a0f870172` |

## C. Analyses specified after a primary result was known and before their own readout

| Record | What it fixed | Used in | Time (UTC) | SHA-256 of the original record | SHA-256 of the released file |
|---|---|---|---|---|---|
| [C1_cutoff_check](files/C1_cutoff_check.md) | Contact-cutoff sensitivity (0.55, 0.60, 0.65 nm) on the 24 biased WFD/WDF runs. | SI Section S10. | 2026-11-25T06:08Z (file time) | `b035b7674f1dfc9e0a1594a326ba4bcf292a04904cc77dfc67faef7187343c12` | `b035b7674f1dfc9e0a1594a326ba4bcf292a04904cc77dfc67faef7187343c12` |
| [C2_common_geometry_plan](files/C2_common_geometry_plan.md) | Common geometric support and weights within each restraint arm. | SI Section S12, Tables S8 and S9. | 2026-11-25T09:33Z (file time) | `ff2783bf1d6ca96f3e3e008e9036e1c846e04f70e0d3ee911367ec107a7a7cac` | `49ca4808376376d72330ca15691ef6c1f8161623ea7183d03cb6951788067888` |
| [C3_third_peptide_plan](files/C3_third_peptide_plan.md) | Held-out test of whether a two-edge layout label improves prediction of a third-peptide contact. | SI Section S14. | 2026-11-25T09:09Z (file time) | `974166b5c6a5e8deaaf5053e6fd866533deeb7e34f0d9f7f9ef753cb746c9737` | `4e3696333620d8064ca4ecebd0b39726c372e25535439527df985a0ddf785c71` |
| [C4_third_peptide_execution](files/C4_third_peptide_execution.md) | One-time execution rules and the 1% threshold for C3. | SI Section S14. | 2026-11-25T09:16Z (file time) | `8ca2be13fe83cc162674f3b14c16da09f8a020bce991d9cd2ebc2c1961430797` | `431d6cffec58c4c7c6bc4d8c8313ba23cc043f1f31dc2f7f3bd5e0655d6611a8` |
| [C5_third_peptide_lock](files/C5_third_peptide_lock.json) | Digest lock for C3 and C4. | SI Section S14. | 2026-11-25T09:16Z (file time) | `03972e1639c26c9d46ecb7157f8601903741d84520dc74a1cd81192ea2107177` | `2e85d6e80a93613f7398021da17ee1dc0e857f2a130aaa42a17798dc7524e5c7` |
| [C6_random_pose_plan](files/C6_random_pose_plan.md) | The conditional random-pose reference for KWW/WKW: what is kept, what is randomized, the support requirement and the single primary comparison. | SI Section S20; one limiting sentence in the main text. | 2026-12-03T09:33Z (file time) | `8e426a8e91b1ef8744b76db67e5f1a0265964482b73532649c0109082bb31440` | `15c9c27a03a6246bc35e77b7688e669bdd59d69fd9d082e15ffbfab4b55a5f2c` |
| [C7_random_pose_disposition](files/C7_random_pose_disposition.md) | Post-release ruling: no formal full-pool inference for the second pair, retained-sample comparison descriptive only, limits on use in the manuscript. | The limits stated with SI Section S20. | 2026-12-04T04:12Z (file time) | `88bed59c000beedbbba35778a10a7ce9c07ac3c8fd0baeec3b6959002b6b1490` | `dc0bc755f767ec29b49f022dd79112374253279714889dcba70a7ce3196f21eb` |

## D. Experimental observable (not computed)

| Record | What it fixed | Used in | Time (UTC) | SHA-256 of the original record | SHA-256 of the released file |
|---|---|---|---|---|---|
| [D1_scalar_coupling_preread](files/D1_scalar_coupling_preread.md) | Input requirements for any forward calculation of side-chain scalar couplings. The input audit did not pass; no coupling was computed. | Main text, ‘Experimental tests of site presentation and interface composition’. | 2026-12-06T14:36Z (file time) | `f221df99e1d8eb01076c3fb47b45729f291527fa15eada3e0664bf3791486b63` | `f221df99e1d8eb01076c3fb47b45729f291527fa15eada3e0664bf3791486b63` |

## E. Unrestrained WFD/WDF mixed test

| Record | What it fixed | Used in | Time (UTC) | SHA-256 of the original record | SHA-256 of the released file |
|---|---|---|---|---|---|
| [E1_mixed_design](files/E1_mixed_design.md) | Two compositions, two atomistic configurations, the matched CG comparison, direction of strict duals, two windows and batch decisions. This is the exact design named in E2. | SI Section S3 and the unrestrained-mixture direction test. | 2026-11-14T10:16Z (file time) | `44a9ca85a236fe6996c41d198858effdac9954e9b376522dca295549ac3416f5` | `0a0d225d984ed99471100eb9e90b8242b084424c818bf387f18ceb54d7c2d99b` |
| [E2_mixed_science_lock](files/E2_mixed_science_lock.json) | Internal freeze of E1. AA jobs had been submitted but were still pending at the check just before freezing. No scientific arrays of this WFD/WDF test had been opened; earlier KWW/WKW results were known. | Timing and scope of the unrestrained WFD/WDF test (SI Section S3). | 2026-11-14 12:31:29 UTC (stated in the record) | `8f8d9186c533d378f0d16cbae5f475f97ba18d9b98ff14bed0dbb63e930e41c9` | `22de5ed89e884de56236d3d9af779168f46fa56ca3f50bff5ddd0eef1ca3b026` |
| [E3_mixed_reader_registration](files/E3_mixed_reader_registration.json) | Final reader registration, binding E2; the matched CG result was to be locked before AA scientific exposure. | Readout sequence for SI Section S3. | 2026-11-14T12:31:29.525849+00:00 (stated in the record) | `2283bbb95f30be81c3210364d73ccf65e4f15e68e0a9d42eeea8bdb291750c97` | `88141431b6a4aaba09c902e22c285da735204be2cd48f1aaad1a6bdad9de96ad` |

## F. CG sequence substitution at 200 peptides

| Record | What it fixed | Used in | Time (UTC) | SHA-256 of the original record | SHA-256 of the released file |
|---|---|---|---|---|---|
| [F1_sequence_reading_note](files/F1_sequence_reading_note.md) | Two directional tests with all orientation terms retained: substituting a WKW target in KWW background was expected to raise entry into target strict duals; substituting a WKW background around a KWW target was expected to raise entry into three-edge layouts. Each uses the designated single-site starting state. | Sequence-substitution Results; SI Section S6 gives the separate role-normalized composition check. | 2026-11-08T18:45Z (file time) | `ef383b68c9f8c532be0f4729b1063fc12646271e91c4bccf871df3cf3546b0a6` | `778876f4a4efb6de70dee15c6c848d79a2fa98cfe627958e677aa209a2652bb1` |
| [F2_sequence_reading_lock](files/F2_sequence_reading_lock.json) | Internal preproduction lock of F1. The directions drew on earlier observations; the hypothesis selection was not blind. | Timing of the two sequence-substitution predictions. | 2026-11-08T19:00:08.360Z (stated in the record) | `5ca553bf2f72819a7e7426cebaea11fa8006448975cb62205fffeb9f2125e07c` | `f1e4f10135532413c4223118ba7370bd5e8f24087663f306ca6810e884566373` |

Archive checks: the design digest in A2 matches A1 and the lock digest in A3 matches A2; the corresponding E2/E1 and E3/E2 links also match. The F1 digest matches F2. These links hold for the original records and for the released files. Both F1 and F2 also match the hashes in the subsequent CG acceptance receipt, which is not part of this repository (checked on the original records). Dates labelled ‘file time’ are filesystem metadata, not registration events.

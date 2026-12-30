# Static check: can the two ring models start from the same configuration?

Section S59 of the Supporting Information. Twelve full-system configurations at 350 ns, from the Q4/TC5 and Q4/SC4 KWW runs with
the Trp2-Trp3 dihedral kept (A) or removed (H), three packings each. Every configuration is evaluated with the four production
parameter sets of its packing. No configuration is propagated.

| File | Content |
| --- | --- |
| PROTOCOL.md | Screening rule and limits, written before the cross-evaluation |
| NOTES.md | Readout and checks of the single points |
| engine.py | 48 GROMACS single points; writes engine_points.tsv, engine_checks.tsv, engine_audit.json |
| screen.py | Pairs above 10, 20 and 40 RT after the exchange; writes pairs.tsv, gate.tsv, coverage.tsv |
| verification.py | The same pair counts from a separate cell-list search; writes verification.json |

The configurations are in `common_start__KWW_ring_exchange__part14.tar.gz` of the Zenodo input record. To repeat the
calculation:

1. Unpack the archive. It contains `common_start/configurations` and `kww_beads/frames.tsv`.
2. Create `common_start/force_field` and place the three Martini 3.0.0 files there: `martini_v3.0.0.itp`,
   `martini_v3.0.0_solvents_v1.itp` and `martini_v3.0.0_ions_v1.itp`. The programs check their SHA-256.
3. Remove or rename `engine_points.tsv`, `engine_checks.tsv` and `engine_audit.json`, then run `python3 -B engine.py` with `gmx`
   on the path. `screen.py` and `verification.py` need NumPy, and `screen.py` also needs SciPy.

With GROMACS 2026.2 the tables are reproduced exactly.

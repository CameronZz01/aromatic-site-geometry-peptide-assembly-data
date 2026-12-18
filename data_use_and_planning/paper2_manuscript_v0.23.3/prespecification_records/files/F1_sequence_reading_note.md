# Mixed-sequence N200: reading note (fixed before production, 2026-11-08)

Scope approved by the author in this round: 24 runs, adapted-M3 all-A, KWW/WKW single target × 199 background, four cells, two batches with 3 packings each, 600ns; a separate 72 GPU hours, at most 6 5090 cards. This note predates the new MD and the new results; the questions and directions come from existing results, and it is not presented as a blindly chosen question about an unseen phenomenon.

## Estimand and primary questions

The target is fixed as topology molecule 0 in each box, and the other 199 are background. Sites 1/2 of each peptide are numbered by the chain order of its own two aromatic residues. The four cells change only the arrangement of target/background, do not change the original A orientation potential, and do not claim a pure distance causal effect.

The two primary comparisons:
1. In a KWW background, WKW target − KWW target: the opportunity-normalized proportion from single-site starts to the shared-P layout; expected to rise.
2. With a KWW target, WKW background − KWW background: the opportunity-normalized proportion from single-site starts to the three-edge layout; expected to rise.

All four cells are reported together; the corresponding responses under the other background/target and the difference-in-differences are scope and condition-dependence results, and no exclusive division of roles is prespecified. The old pure-system results serve only as an external reference; the new four cells share six new packing design blocks. What is shared is the centre/rotation design and the specified seeds, not identical coordinates for all atoms/water/ions.

## Frames, windows and readouts

Keep the M3 mapping of the old N200, the 0.60nm aromatic residue contact definition, and the 1ns read grid 0.5…599.5ns. Primary window 0.5–299.5ns, late window 300.5–599.5ns; endpoint lags 1/10ns, not crossing windows; 299/290 start-time pairs per window.

Bead contacts are folded into residue contact keys and then deduplicated by partner molecule identity. The whole-box key encoding, the nine classes of joint layout and the six classes of single-site layout follow the existing LAYOUT_SUCCESSOR, and definitions are not adjusted to suit the results. O, I_site, U, n1/n2 and exclusive partners, joint retention and R are listed side by side under their original definitions; O is not treated as a number of common partners, and endpoint retention is not written as a continuous lifetime.

Save the all-peptide d and the raw contact keys on the same grid, to complete the records needed for future partner-geometry analysis; for now, no new distance predictor is run automatically and the grid is not extended to 0.1ns. Rows without start opportunities are recorded as not estimable; coverage/opportunity counts and the raw per-run values must be reported with the results. The weaker coverage of retention cannot be replaced by the high coverage of entry.

## Comparisons, replication and result exits

Batches A/B each have 3 packing design blocks; the per-block four-corner differences and each batch are reported separately, and pooling the six blocks is only supplementary. Multiple time windows, lags and layouts are not additional independent replicates; the three-run range is a description, not a confidence interval. No uncalibrated significance or probability of success is given, and "all ranges separated" is not used to certify a general mechanism automatically.

The predictions are presented in full by two batches, two lags and two windows: whether the direction/range replicates, whether the effect appears only in some conditions, and whether coverage is insufficient or the runs are unresolved. If the expected difference does not appear, the original result is kept; no time horizon is added, layouts are not changed, windows are not picked, and sequences are not expanded to chase positives. The original AA–CG UNKNOWN and the sampling NOT_ASSESSED are not automatically upgraded by this package.

## Engineering and readout

Technical: for each run, check species/termini/net charge, native preparation and the 600ns final state, warnings/checkpoints, and data integrity; the automatic readout is READOUT_COMPLETE_PENDING_ROOT, which is not scientific acceptance. Only after the complete comparison of both batches lands locally is the ROOT scientific integration formed.

The short calibration on each card uses the original TPR and the CPT of its own production run; the short segment joins naturally into the same 600ns and is not counted as a new independent run. Only the thread/concurrency organization is changed, not physical parameters/seeds/duration. Failed runs are isolated and healthy runs continue; historical EM failures are not retried automatically, and no scope is added.

The clustering process/wet-lab interface is a separate evaluation; this round does not call aromatic connected components real morphology/phase separation, does not convert O or R into spectroscopy/FRAP, and does not add nucleation or evaporation rules ad hoc to the read definitions.

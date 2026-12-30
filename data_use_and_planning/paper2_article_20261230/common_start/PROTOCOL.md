# Common starting configurations for Q4 KWW: compatibility first, mechanism second

2026-12-30. A retrospective engineering gate, set after the directions of the original window means and the frame-by-frame
ranges were known and before any cross-evaluated single point was computed. It uses existing coordinates only. The criteria
of Section S59 are unchanged. "Starting configuration" means a branch point in a system that has already evolved, not the
random packing shared by the arms before energy minimisation.

## Fixed samples and question

Q4 terminal beads, 600 peptides, 612 u per peptide. TC5 and SC4 rings, each with the aromatic torsion retained (A) or
removed (H), three packings. Each source is the full-system final state of production at 350 ns (md.gro, with water, ions,
box and velocities). No frame is selected by G, U, approach or potential energy. The 12 fixed parent states are three
packings under four histories, not 12 independent starting points. Every parent state is evaluated with all four production
potentials. The frame statistics of all 7,200 Q4/Q5 frames at 0.60 nm (50.5-349.5 ns) are examined separately, as a post hoc
check of the support for matching. Choosing paths by the largest cluster after treatment cannot establish a fixed local
state.

## Static gate

1. Check particle order, composition, masses, torsion terms, parameters and exclusions of the systems that share a packing.
   Evaluate one rerun single point of the same solvated final state with the production TPR, and record the potential energy
   and the short-range LJ term. This is not one step of dynamics. Separately, compute the unshifted minimum-image LJ energy
   of every nonexcluded pair that involves a reassigned ring bead, including virtual sites 7 and 13, with sigma and epsilon
   of the actual bead types; count each pair once. Report the native and the switched ring potential, separated into
   intramolecular, interpeptide, water and ion pairs. The geometric check uses the precision of the GRO file. It differs
   from the engine in the rebuilt virtual sites, the potential shift and the truncation, so agreement of the two totals is
   not a test.
2. RT at 303 K is the thermal scale. Conservative screening line for this project: if, after the ring types of one parent
   state are exchanged, at least 1% of the peptides (6 of 600) take part in a positive LJ pair that rises from at most 20 RT
   to more than 20 RT, the direct switch is abandoned. Report all counts at 10, 20 and 40 RT, the background under the native
   potential, the extremes and the change in nonbonded energy; the main line does not change with the result. The line is an
   engineering veto against widespread artificial repulsion, not a recognised instability threshold, a free-energy barrier
   or a material property. Inconsistent input or abnormal values also stop the procedure. All 12 parent states are judged
   together; no high-energy state is removed, and the switch is not made one-directional because one direction is easier.
3. U and G of a frame do not depend on the label of the potential. At fixed coordinates the ring nonbonded term and the
   torsion are additive across the four potentials. The difference of differences of the energies is therefore only a check
   of the implementation, with a tolerance of about 2 kJ/mol for the floating-point precision of a whole box; a larger value
   is examined first. A mechanism would need later dynamics. The sign of a single-point energy does not replace a dynamic
   result, whatever the single points show.

## Dynamic question and stopping point

If the gate passes, a comparable initial relaxation, the power and the resources still have to be confirmed before any
production is arranged. The intended estimate is (H - A)SC4 - (H - A)TC5 for each parent state. The main endpoint is U per
peptide in one common time window, with G as support. Sources are weighted equally within a packing and then combined over
the three packings, with the sign and the spread listed for each source; frames and arms are not replicates. A nonzero
difference of differences is not a reversal. A reversal requires both directions to hold separately. Only the starting
state is fixed, not the later history of association. If the precision is insufficient, or if an abrupt change of parameters
is hard to interpret, the result is recorded as unresolved and the work stops. It is not allowed to change the window or the
terminal beads afterwards, to relax the arms separately and still call them the same state, or to add sequences or start a
parameter scan. A gradual coupling or a preparation in a shared intermediate potential would be a different question. No
remote resources are used here.

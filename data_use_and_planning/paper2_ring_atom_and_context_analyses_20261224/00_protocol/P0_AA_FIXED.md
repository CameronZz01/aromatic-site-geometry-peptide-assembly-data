# P0-AA fixed analysis protocol | Atom-resolved recount of aromatic ring heavy-atom contacts (v0.29)

**Status**: fixed before any new scientific readout was run; digests locked in `PROTOCOL.sha256`.
**Status of the evidence (Rule 3)**: a post hoc representation-robustness analysis of the 48 existing atomistic intervention trajectories (28.8 μs), fixed before it was run. **No new MD.** It provides no new independent simulation samples and is not a validation against solution experiments.

---

## 1. Scientific question and stopping condition

The three core observations on the molecular interface in Section 4 of the manuscript were obtained with distances between Martini mapped beads (0.60 nm, SI Table S2a). This analysis tests whether they hold for **close contacts defined directly by the heavy atoms of the aromatic rings**:

- **H1 (a shared partner coexists with additional neighbours; Fig. 7a, Tables S14 and S103)**: for the 24 restrained molecules, examine all 31 other peptides in the box (23 like and 8 unlike), and record the five mutually exclusive and exhaustive states and the number of distinct partners $U$ (with $N_1, N_2, I$). WFD/WDF is the main test; KWW/WKW is a separately labelled descriptive extension.
- **H2 (the two sides of an unlike pair respond unequally; Fig. 7c, Tables S33 and S83)**: rebuild the 16-state 4-bit masks of all $24 \times 8 = 192$ unlike pairs, test $D = \Delta X_2 - \Delta Y_2$, and keep three denominators strictly apart: (a) unlike pairs in aromatic contact; (b) all 555,072 possible unlike pair–frames; (c) shared unlike partners per molecule (in particular, whether the earlier `24/24` versus `11/24` reversal between denominators holds).
- **H3 (both peptides use two sites, $M$; Fig. 7d, Table S33)**: test how $\Delta M$ depends on the sequence pair (WFD/WDF or KWW/WKW) and on the atomistic model (AA-C or AA-F). The difference between model responses ($\Delta M_{\text{AA-F}} - \Delta M_{\text{AA-C}}$) uses a two-sample Welch 95% *t* interval computed directly from the two sets of six matched responses. A difference between models is never inferred from one interval including zero and the other not.

**Stopping condition**: finish both windows (main 10–299 ns, later 310–599 ns) of all 48 trajectories at the four heavy-atom cutoffs and with the 0.60 nm mapped control, pass every independent check in `06_independent_checks/`, report all results at **Gate 1** and stop. No cutoff is added or removed, and no hydrogen-bond, salt-bridge or energy branch is added, because of a single result.

---

## 2. Contact definitions and cutoffs

1. **Heavy atoms of the aromatic rings (`ATOM_SELECTION.tsv`)**:
   - **Trp**: the nine heavy atoms of the indole ring (`CG, CD1, CD2, NE1, CE2, CE3, CZ2, CZ3, CH2`);
   - **Phe**: the six heavy atoms of the phenyl ring (`CG, CD1, CD2, CE1, CE2, CZ`);
   - `CB`, backbone atoms and all hydrogens are excluded. All indices come directly from the 48 production `md.tpr` files, whose SHA-256 digests were checked.
2. **Cutoffs**:
   - **Primary criterion (atomic contact)**: smallest minimum-image distance between ring heavy atoms **$\le 0.45\ \text{nm}$** (an operational definition of proximity, not of oriented $\pi\text{–}\pi$ stacking);
   - **Sensitivity (same scan, one output)**: **$0.40, 0.50, 0.55\ \text{nm}$**;
   - **Original definition (kept in full as a regression control)**: smallest distance between the mass-weighted mapped aromatic beads of Table S2a **$\le 0.60\ \text{nm}$** (still the common definition across atomistic and coarse-grained resolution).

---

## 3. Additional rules

### Rule 1: agreement between the two contact definitions
For each atomic cutoff (0.40, 0.45, 0.50, 0.55 nm) against the 0.60 nm mapped criterion, per frame and per pair:
1. four-cell tables at the edge and pair level: `both`, `mapped_only`, `atomic_only`, `neither`; with the Jaccard overlap, the recall of mapped contacts and the precision of atomic contacts;
2. the `16×16` confusion matrix of layouts of unlike pairs, and the agreement over all pairs and over contacting pairs;
3. a check of the frame registered in `Section S18` (`AA-F, KWW/WKW short, A/p1, 160 ns`): whether `KWW #5 / WKW #29` and `KWW #5 / WKW #25` have the same mask under the 0.60 nm mapped and the 0.45 nm atomic criterion (if not, the frame is not silently replaced).

### Rule 2: five levels of reading (no presumption that 24/24 will recur)
1. **Direction and size both stable**: 0.45 nm, the original 0.60 nm mapping and the sensitivity cutoffs agree in direction with similar effect sizes;
2. **Direction kept, size changed**: the direction is robust across criteria and the size varies systematically with the cutoff;
3. **Partial divergence between systems**: sequence pairs or atomistic models diverge;
4. **Direction reversed**: the original conclusion clearly depends on the contact representation;
5. **Not estimable or interval too wide**: too few contacts, or a 95% interval too wide to resolve the direction.

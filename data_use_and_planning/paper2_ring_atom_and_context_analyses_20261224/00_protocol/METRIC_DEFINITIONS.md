# P0-AA: exact mathematical and statistical definitions (METRIC_DEFINITIONS.md)

## 1. Trajectory windows and coordinate reconstruction
- **Samples**: 48 production trajectories (`RUN_MANIFEST.tsv`), 60,001 frames each (0–600,000 ps, 10 ps spacing). The SHA-256 of every trajectory and `md.tpr` was checked.
- **Analysis grid**: identical to the established atomistic readout. Main window `main`: `10,000–299,000 ps` (every 100 ps, **2,891 frames**). Later window `shift`: `310,000–599,000 ps` (every 100 ps, **2,891 frames**).
- **Periodic boundaries and whole molecules**: for each frame with orthorhombic box $\mathbf{L} = (L_x, L_y, L_z)$ (checked to be nearly cubic), every peptide (59 atoms for WFD/WDF, 73 atoms for KWW/WKW) is unwrapped by minimum image from its first atom, $\mathbf{r}_a^{\text{whole}} = \mathbf{r}_0 + \text{mic}(\mathbf{r}_a - \mathbf{r}_0, \mathbf{L})$ (the same procedure as `SI Section S2` and the established script `charge_counts.py`; the largest extent of a tripeptide is $< 1.8\ \text{nm} \ll L/2 \approx 2.75\ \text{nm}$, so the reconstruction is unique). Minimum-image distances are then taken between aromatic sites of different molecules.

## 2. Distances between aromatic sites and the 4-bit contact mask
- The box holds 32 peptides. The first 24 (indices `0..23`) are the restrained group $X$ (WFD or KWW) and the last 8 (indices `24..31`) are the free partners $Y$ (WDF or WKW). Each peptide has two aromatic sites in sequence order (site 1 index `0`, site 2 index `1`), 64 sites per box.
- **Ring heavy-atom criterion**: the distance between site $p$ (molecule $u$) and site $q$ (molecule $v \ne u$) is the smallest minimum-image Euclidean distance between the heavy atoms of the two aromatic rings:
  $$d_{\text{atom}}(p, q) = \min_{a \in \mathcal{R}_p,\, b \in \mathcal{R}_q} \|\text{mic}(\mathbf{r}_a - \mathbf{r}_b, \mathbf{L})\|_2$$
  For cutoff $c \in \{0.40, 0.45, 0.50, 0.55\}\ \text{nm}$, edge $(p,q)$ exists if $d_{\text{atom}}(p, q) \le c$.
- **Mapped-bead criterion (0.60 nm regression control)**: aromatic mapped beads are built with the mass weights of `SI Table S2a` (C = 12, N = 14; Trp `SC3` is the geometric centre of the four beads `SC1, SC2, SC4, SC5`); the edge exists if the smallest minimum-image distance between the mapped beads of the two residues is $d_{\text{map}}(p, q) \le 0.60\ \text{nm}$.
- **4-bit mask of an unlike pair (192 pairs per frame)**: for each $u \in \{0..23\}, v \in \{24..31\}$,
  $$m(u,v) = 1\cdot e(u_0,v_0) + 2\cdot e(u_0,v_1) + 4\cdot e(u_1,v_0) + 8\cdot e(u_1,v_1) \in \{0,\dots,15\}$$
  identical to the 16 states of `SI Section S2`:
  - `No contact`: `{0}`
  - `Single edge (E1)`: `{1, 2, 4, 8}`
  - `Focal X strict dual (FOCAL2)`: `{5, 10}`
  - `Partner Y strict dual (PARTNER2)`: `{3, 12}`
  - `Joint two-site use (M)`: `{6, 9, 7, 11, 13, 14, 15}` (with `SAME={9}`, `CROSS={6}`, `E3={7,11,13,14}`, `E4={15}`)
  - All two-site use by $X$: `FOCAL2 ∪ M = {5, 6, 7, 9, 10, 11, 13, 14, 15}`
  - All two-site use by $Y$: `PARTNER2 ∪ M = {3, 6, 7, 9, 11, 12, 13, 14, 15}`

## 3. The three core measures (H1, H2, H3) and their denominators

### H1: partner state of a restrained molecule ($24 \times 2891 = 69,384$ molecule–frames per run and window)
For each $u \in \{0..23\}$ and all 31 other molecules $v \ne u$ of the frame, let $A_u$ be the set of molecules touching site 1 of $u$ and $B_u$ the set touching site 2, with $N_1 = |A_u|$, $N_2 = |B_u|$, $I = |A_u \cap B_u|$ and $U = |A_u \cup B_u| = N_1 + N_2 - I$. Five mutually exclusive and exhaustive states (total 100%):
1. `none`: $U = 0$
2. `one_site`: $U > 0$ and ($N_1 = 0$ or $N_2 = 0$)
3. `disjoint`: $N_1 > 0, N_2 > 0$ and $I = 0$
4. `single_shared`: $I = 1$ and $U = 1$ (one shared partner and no other neighbour)
5. `shared_plus_other`: $I \ge 1$ and $U \ge 2$ (at least one shared partner and at least one other neighbour)

Also reported: the per-molecule means $N_1, N_2, L = N_1 + N_2, I, U$ (zeros included) and the sharing fraction conditional on having a partner, $O = \text{mean}_{U>0}(I/U)$.

### H2: asymmetry between the two sides of an unlike contact (three strictly separate denominators)
1. **Denominator 1 (contacting unlike pairs, $D = \sum_{m=1}^{15} h_m$, with $D > 0$ required in every run)**:
   $$X_2^{\text{cont}} = \frac{h_{\text{FOCAL2}} + h_M}{D},\quad Y_2^{\text{cont}} = \frac{h_{\text{PARTNER2}} + h_M}{D},\quad \Delta'_{\text{rev}} = X_2^{\text{cont}} - Y_2^{\text{cont}} = \frac{h_{\text{FOCAL2}} - h_{\text{PARTNER2}}}{D}$$
   Response to the restraint: $D_{\text{resp}} = \Delta X_2^{\text{cont}} - \Delta Y_2^{\text{cont}}$ (near minus far arm, or short minus mid arm).
2. **Denominator 2 (all possible unlike pair–frames, $T = 192 \times 2891 = 555,072$)**:
   $$X_2^{\text{all}} = \frac{h_{\text{FOCAL2}} + h_M}{T},\quad Y_2^{\text{all}} = \frac{h_{\text{PARTNER2}} + h_M}{T}$$
3. **Denominator 3 (shared unlike partners per molecule, as in Table S83)**:
   mean number of shared unlike partners per $X$ molecule and frame, $S_X^{\text{mol}} = (h_{\text{FOCAL2}} + h_M) / (24 \times 2891)$; per $Y$ molecule, $S_Y^{\text{mol}} = (h_{\text{PARTNER2}} + h_M) / (8 \times 2891)$. The number of the 24 matched starts with $\Delta S_X^{\text{mol}} > \Delta S_Y^{\text{mol}}$ is compared with the earlier `11/24`.

### H3: joint two-site use $M$ and the difference between models
- Per contact, $M^{\text{cont}} = h_M / D$; per possible pair, $M^{\text{all}} = h_M / T$.
- **Unit of inference**: each `(system, config)` has $n = 6$ matched starts (`A/p1..B/p3`). `near − far` (WFD/WDF) or `short − mid` (KWW/WKW) is taken within a start, and the six differences give an individual two-sided 95% paired *t* interval ($\text{df} = 5, t_{0.975,5} = 2.5705818$).
- **Difference between model responses (AA-F minus AA-C)**: Stage 1.2 established that the six starting packings and box lengths of AA-C and AA-F are independent, so a two-sample Welch *t* interval is used (Welch–Satterthwaite degrees of freedom, `scipy.stats.t.ppf(0.975, df)`).

## 4. Agreement between the two contact definitions (Rule 1)
For every trajectory, window and cutoff $c$, the atomic mask $m_{\text{atom}}^{(c)}$ is compared with the mapped mask $m_{\text{map}}^{(0.60)}$:
- **Overlap of contacting unlike pairs** ($m > 0$): `n_both`, `n_map_only`, `n_atom_only`, `n_neither`, Jaccard $= n_{\text{both}} / (n_{\text{both}} + n_{\text{map\_only}} + n_{\text{atom\_only}})$;
- **Overlap of all aromatic edges in the box** ($32 \times 31 / 2 \times 4 = 1,984$ possible site edges per frame): the same four counts and Jaccard;
- **Agreement of the 16 layouts**: (a) fraction of all 555,072 unlike pair–frames with $m_{\text{atom}} == m_{\text{map}}$; (b) the same fraction among pairs in contact under both definitions ($m_{\text{atom}} > 0 \land m_{\text{map}} > 0$), with the full `16×16` confusion matrix.

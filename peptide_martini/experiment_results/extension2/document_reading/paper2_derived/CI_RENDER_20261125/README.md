# Molecular renders of the conformational-intervention systems (first batch, 2026-11-25)

Execution line. Purpose: draw a few key data points of the atomistic intervention as concrete molecular pictures, for visual inspection and for use in the manuscript. **Each image is one frame: an illustration, not evidence. Fractions, frequencies and directions are those of the accepted readouts.** All images were ray-traced with PyMOL 3.1.8.

Start with the two overview sheets in `sheets/`:

| Sheet | Content |
|---|---|
| `sheets/boxes_six_runs_160ns.png` | The whole 32-peptide box: two configurations × unbiased / rings separated / rings near, start A/p1, 160 ns. WFD purple, WDF green, aromatic rings drawn thick. Same camera and zoom in every panel. |
| `sheets/pair_layouts_160ns.png` | One molecule pair for each of the three contact layouts (WFD uses two sites on one WDF site; WDF uses two sites on one WFD site; both use two sites), two configurations × separated / near. Dashes join the ring centroids at the two ends of a registered edge. |

Single images are in `png/` (23 images); scene files (PDB plus a json of the same name holding the numbers used in the captions) are in `scenes/`. `FRAMES_OVERVIEW.txt` lists, for each of the six trajectories, the largest piece and the registered contact-pair counts at each of the 12 saved time points, so that one frame is not taken as representative.

## Data source and what was not done

- Only the technical coordinate cache accepted by the expert line was read: `GEOMETRIC_OPPORTUNITY_20261124/adequacy/coordinates/<run>/COORDINATES.npz` (heavy-atom coordinates, ring centroids and registered contact masks of six trajectories at 12 time points each). **No original trajectory was decoded, the cluster was not accessed, and no statistic reported in the paper was formed here.**
- Only the six trajectories from start A/p1 were available locally; the trajectories of the other starts are on the cluster and were not retrieved.

## Frame and pair selection rules (fixed before looking at the images)

- Whole box: for each trajectory, the saved time point closest to the midpoint of the original primary window (154.5 ns), i.e. 160 ns.
- Molecule pairs: in the same frame, the **first** WFD–WDF pair (in molecule-number order) whose registered mask belongs to the layout class. Different images show different molecule pairs, not one pair over time.

## Things to keep in mind when looking at the images

- "Pieces" use a display criterion: two peptides are joined if any pair of their heavy atoms is within 0.45 nm. This is not the registered contact definition (mapped aromatic sites within 0.60 nm). The captions also give the registered contact-pair counts of the frame.
- Pieces are made whole across the periodic boundary and then placed back in the box, so some pieces extend beyond the box outline; a piece that spans the whole box has no unique whole image.
- The dashes are drawn between ring centroids for readability; the registered edge is defined on the mapped sites, and the two are not the same distance.
- Single frames fluctuate strongly: for example, in the AA-C near-arm trajectory the largest piece ranges from 15 to 32 peptides over the 12 time points, while the registered WFD–WFD contact-pair count stays within 40–54. For trends, use `FRAMES_OVERVIEW.txt` and the accepted six-start statistics, not single frames.
- This is a small model box of 32 peptides at about 317 mM, not an experimental morphology.

## Reproduction

```
python3 -I -B make_scenes.py <coordinates directory> .
/Applications/PyMOL.app/Contents/MacOS/PyMOL -cq render_ci.py -- scenes png
python3 -I -B make_sheets.py .
python3 -I -B frames_overview.py <coordinates directory>
```

To rotate a scene yourself: `/Applications/PyMOL.app/Contents/MacOS/PyMOL scenes/AAF_near_box.pdb` (chain A is WFD, chain B is WDF; the B-factor is the size rank of the piece the peptide belongs to, 0 for the largest).

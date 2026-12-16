# Supplementary KW molecular examples — output and source

The display rule is in SELECTION.md (written before decoding the designated
frame, after scientific readout). On the frozen AA-F A/p1 short trajectory
the prescribed frame exists and both classes were present; no fallback was used.
The XTC SHA-256 is 065a0e07512c99ecd5b76f412be2d90b4c684aa705b672d6758d4abeb9a9d037.
Coordinates and residue order are from the registered reconstruction, not a
generated structure. The molecule IDs below are one-based across the box.

| Panel | KWW molecule | WKW molecule | Mask | Intermolecular edges by residue position (KWW:WKW) |
|---|---:|---:|---:|---|
| a | 5 | 29 | 10 | W2:W3, W3:W3 |
| b | 5 | 25 | 14 | W2:W3, W3:W1, W3:W3 |

Both neighbours are present at the same time; they are not successive states.
The two views separately apply the same prescribed pair-alignment rule at a
common scale; they are not two boxes or a structural comparison of bias arms.
The dashed lines mark registered mapped-site edges and do not imply chemical
bonds. The two matrices allow the sequence positions to be read despite
projection/occlusion in the 3D view.

Reproduction: run select_frame.py with the project Anaconda environment, run
PyMOL in this directory with "-cq render.py", then run plate.py. The pair PDBs
contain bonded heavy atoms and continuously imaged, rigidly transformed
coordinates (angstrom); SELECTION_RESULT.json contains the original box,
image shift, ring centres in display coordinates, registered masks and direct
mapped-bead minimum distances. The selected pair masks matched the native
registered key kernel, independent minimum-image distances, and a direct
Euclidean recount in the chosen image. The official scientific readout is
unchanged; nothing in this figure constitutes another replicate.

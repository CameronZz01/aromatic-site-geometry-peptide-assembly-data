#!/usr/bin/env python3
"""The twelve saved time points of each of the six cached runs: largest piece by the display criterion (heavy atoms within 0.45 nm)
and registered pairs in contact. Context for the single rendered frames; illustration only, not a statistic of the paper."""
import sys
from pathlib import Path
import numpy as np
SRC = Path(sys.argv[1])
RUNS = {'AA-C unbiased': 'hetaa__X24Y08__AA_C__N32__HIGH__A__p1', 'AA-C separated': 'ciaa__X24Y08__AA_C__FAR__A__p1', 'AA-C near': 'ciaa__X24Y08__AA_C__NEAR__A__p1',
        'AA-F unbiased': 'hetaa__X24Y08__AA_F__N32__HIGH__A__p1', 'AA-F separated': 'ciaa__X24Y08__AA_F__FAR__A__p1', 'AA-F near': 'ciaa__X24Y08__AA_F__NEAR__A__p1'}
first = True
for label, rid in RUNS.items():
    z = np.load(SRC / rid / 'COORDINATES.npz', allow_pickle=False)
    species = [str(s) for s in z['species']]; ix = [m for m, s in enumerate(species) if s == 'WFD']; iy = [m for m, s in enumerate(species) if s == 'WDF']
    if first:
        print('time points (ns):', ' '.join('%4.0f' % (t / 1000) for t in z['time_ps'])); first = False
    big, xx, xy = [], [], []
    for f in range(len(z['time_ps'])):
        x, box, n = z['whole_heavy_nm'][f], z['box_nm'][f], len(species)
        adj = np.zeros((n, n), bool)
        for i in range(n):
            for j in range(i + 1, n):
                d = x[j][None] - x[i][:, None]; d -= box * np.round(d / box)
                adj[i, j] = adj[j, i] = (d ** 2).sum(-1).min() <= 0.45 ** 2
        comp = -np.ones(n, int)
        for s in range(n):
            if comp[s] < 0:
                comp[s] = s; stack = [s]
                while stack:
                    i = stack.pop()
                    for j in np.nonzero(adj[i] & (comp < 0))[0]:
                        comp[j] = s; stack.append(j)
        big.append(int(np.bincount(comp).max()))
        m = z['original_contact_masks'][f]
        xx.append(int(np.triu(m[np.ix_(ix, ix)] != 0, 1).sum())); xy.append(int((m[np.ix_(ix, iy)] != 0).sum()))
    print('%-15s largest piece of 32: %s | mean %.1f' % (label, ' '.join('%4d' % v for v in big), np.mean(big)))
    print('%-15s registered WFD-WFD pairs: %s | mean %.1f' % ('', ' '.join('%4d' % v for v in xx), np.mean(xx)))
    print('%-15s registered WFD-WDF pairs: %s | mean %.1f' % ('', ' '.join('%4d' % v for v in xy), np.mean(xy)))

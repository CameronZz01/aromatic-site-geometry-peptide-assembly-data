"""Choose one typical cluster contact per condition by rule, for the snapshots of Figure 5a. Reads only.

  python pick_contact.py LABEL_DIR OUT.json      WFD, 600 peptides, adapted beads, three packings

Candidates: new contacts (as in cluster_contacts.py) between two clusters that each hold at least 10% of the peptides, with 20
frames of follow-up. Pick: the smallest squared distance of log(1 + links between the two groups) from the median curve."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from cluster_contacts import shared
out = {}
for arm, label in (("A", "retained"), ("H", "removed")):
    C = []
    for r in (1, 2, 3):
        z = np.load(Path(sys.argv[1]) / f"WFD_r{r}_{arm}.npz"); L, T, E, O = z["label"].astype(int), z["time"], z["edge"].astype(int), z["offset"]; F, n = L.shape
        for t in range(F - 21):
            size = np.bincount(L[t]); big = np.flatnonzero(size >= 0.10 * n); g = [np.flatnonzero(L[t] == b) for b in big]
            if len(g) < 2: continue
            nxt = shared(L[t + 1], g, n)
            for i in range(len(g)):
                for j in range(i + 1, len(g)):
                    if nxt[i, j] < 0.5 or any(shared(L[s], [g[i], g[j]], n)[0, 1] >= 0.5 for s in range(max(0, t - 10), t)): continue
                    ins = np.zeros(n, int); ins[g[i]] = 1; ins[g[j]] = 2
                    N = [int((ins[E[O[s]:O[s + 1], 0]] * ins[E[O[s]:O[s + 1], 1]] == 2).sum()) for s in range(t + 1, t + 21)]
                    a, b = (g[i], g[j]) if len(g[i]) >= len(g[j]) else (g[j], g[i]); C.append(dict(packing=r, last_apart_ns=float(T[t]), larger=a.tolist(), smaller=b.tolist(), links=N, together=[float(shared(L[s], [a, b], n)[0, 1]) for s in range(t + 1, t + 21)]))
    X = np.log1p([c["links"] for c in C]); d = ((X - np.median(X, 0)) ** 2).sum(1); k = int(d.argmin()); c = C[k]
    out[label] = dict(arm=arm, candidates=len(C), median_links=np.median([c["links"] for c in C], 0).tolist(), **c)
    print(label, "candidates", len(C), "packing", c["packing"], "last apart", c["last_apart_ns"], "sizes", len(c["larger"]), len(c["smaller"]), "links", c["links"], "| median", np.median([c["links"] for c in C], 0).tolist())
    for q in np.argsort(d)[:4]: print("   ", round(d[q], 1), C[q]["packing"], C[q]["last_apart_ns"], len(C[q]["larger"]), len(C[q]["smaller"]), C[q]["links"])
json.dump(out, open(sys.argv[2], "w"), indent=0)

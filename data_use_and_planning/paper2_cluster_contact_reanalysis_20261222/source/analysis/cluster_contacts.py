"""What happens when two clusters meet? Reads the membership files of cluster_labels.py; writes one compressed file.

  python cluster_contacts.py LABEL_DIR OUT.npz MIN_SIZE      MIN_SIZE: percent of the box ("5") or peptides ("6p")

For every frame t and every pair of clusters A, B of at least MIN_SIZE present in it, S(s) is the probability that a random
member of A and a random member of B are in the same cluster in frame s (0 at t).
  apart     frames since S was last >= 0.5 (21 = not within the previous 20 frames)
  contact   S >= 0.5 at t+1
For each contact with apart > 5 the pair is followed: S for 50 frames and N, the number of direct links between the
members of A and of B, for 20 frames; links lost in the next frame and links gained since the last, by N."""
import sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
ARM = dict(A="unmodified", H="aromatic term", HPRIME="other term", OFF="both terms", k25="25", k5="5", F25="25 at 0.95 nm", F5="5 at 0.95 nm", N25="25 at 0.80 nm", N5="5 at 0.80 nm")
SMALL = {("TA", "PA"): "unmodified", ("TOFF", "PA"): "both terms, one peptide", ("TA", "POFF"): "both terms, the other 199", ("TOFF", "POFF"): "both terms"}
MEMORY, FOLLOW, LINKS = 20, 50, 20


def name(stem):                            # beads, peptides, sequence, change, packing
    if stem.startswith("original_"): _, i, a = stem.split("_"); return "original", 600, "WFD", ARM[a], i[-1]
    if stem.startswith("N200@"): _, q, t, p, i = stem.split("@")[1].split("__"); return "adapted", 200, q, SMALL[t, p], i
    q, i, a = stem.split("_"); return "adapted", 1200 if q in ("KFF", "FFK", "FKF") else 600, q, ARM[a], i[-1]


def shared(lab, groups, n):                # S for all pairs of groups in one frame
    H = np.zeros((len(groups), n))
    for i, g in enumerate(groups): H[i] = np.bincount(lab[g], minlength=n) / len(g)
    return H @ H.T


def one(job):
    path, size = job; z = np.load(path); L, T, E, O = z["label"].astype(int), z["time"], z["edge"].astype(int), z["offset"]; F, n = L.shape
    least = int(size[:-1]) if size.endswith("p") else float(size) / 100 * n; risk, ev, ser, lnk, turn = [], [], [], [], []
    for t in range(F - 1):
        big = np.flatnonzero(np.bincount(L[t]) >= least - 1e-9)
        if len(big) < 2: continue
        g = [np.flatnonzero(L[t] == b) for b in big]; apart = np.full((len(g), len(g)), MEMORY + 1)
        for s in range(max(0, t - MEMORY), t): apart[shared(L[s], g, n) >= 0.5] = t - s
        nxt = shared(L[t + 1], g, n)
        for i in range(len(g)):
            for j in range(i + 1, len(g)):
                a, b = sorted((len(g[i]) / n, len(g[j]) / n)); met = nxt[i, j] >= 0.5; risk.append((T[t + 1], a, b, met, apart[i, j]))
                if not met or apart[i, j] <= 5: continue
                ins = np.zeros(n, int); ins[g[i]] = 1; ins[g[j]] = 2; K = []
                for s in range(t + 1, min(F, t + 1 + LINKS)):
                    e = E[O[s]:O[s + 1]]; e = e[ins[e[:, 0]] * ins[e[:, 1]] == 2]; K.append(set((e.min(1) * n + e.max(1)).tolist()))
                q = np.full(FOLLOW, np.nan); q[:min(F - t - 1, FOLLOW)] = [shared(L[s], [g[i], g[j]], n)[0, 1] for s in range(t + 1, min(F, t + 1 + FOLLOW))]
                m = np.full(LINKS, np.nan); m[:len(K)] = [len(k) for k in K]
                turn += [(len(ev), len(x), len(x - y), len(y - x)) for x, y in zip(K[:-1], K[1:]) if x]
                ev.append((T[t + 1], a, b, apart[i, j])); ser.append(q); lnk.append(m)
    return name(Path(path).stem), np.array(risk, float).reshape(-1, 5), np.array(ev, float).reshape(-1, 4), np.array(ser, float).reshape(-1, FOLLOW), np.array(lnk, float).reshape(-1, LINKS), np.array(turn, float).reshape(-1, 4)


if __name__ == "__main__":
    with Pool(4) as pool: R = pool.map(one, [(str(p), sys.argv[3]) for p in sorted(Path(sys.argv[1]).glob("*.npz"))], chunksize=1)
    box = lambda k: np.repeat(np.arange(len(R)), [len(r[k]) for r in R])
    np.savez_compressed(sys.argv[2], boxes=np.array(["|".join(map(str, r[0])) for r in R]), risk=np.concatenate([r[1] for r in R]), risk_box=box(1), contact=np.concatenate([r[2] for r in R]), contact_box=box(2),
                        together=np.concatenate([r[3] for r in R]), links=np.concatenate([r[4] for r in R]), turnover=np.concatenate([r[5] for r in R]), turnover_box=box(5))
    print(sys.argv[3], len(R), "boxes", sum(len(r[1]) for r in R), "pair-frames", sum(len(r[2]) for r in R), "contacts")

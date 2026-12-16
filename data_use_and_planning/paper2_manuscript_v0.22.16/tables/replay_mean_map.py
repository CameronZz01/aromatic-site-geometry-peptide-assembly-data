"""Reconstruct conditional edge co-occurrences; portable readout from counts.

Input has one row per start, arm and window. Use scipy and Python 3.
Arm code near/far also denotes short/middle for KWW/WKW.
"""
import csv
from collections import defaultdict
from math import prod, sqrt
from pathlib import Path
from statistics import mean, stdev
from scipy.optimize import brentq
from scipy.stats import t

def reconstruct(q):
    if sum(q) <= 1 + 1e-12:
        raise ValueError("The observed mean number of edges must exceed one")
    z = brentq(lambda z: z - 1 + prod(1 - x*z for x in q),
               1e-9, 1, xtol=1e-15, rtol=1e-15)
    p = [x*z for x in q]
    f = [0.] + [prod(x if mask & (1 << e) else 1-x for e,x in enumerate(p))/z
                for mask in range(1,16)]
    assert abs(sum(f)-1) <= 1e-10
    assert all(abs(sum(f[m] for m in range(1,16) if m & (1 << e))-q[e]) <= 1e-10
               for e in range(4))
    sx,sy = sum(f[m] for m in (5,10)),sum(f[m] for m in (3,12))
    m = sum(f[i] for i in (6,9,7,11,13,14,15))
    return sx+m, sy+m, sx-sy, m

def main():
    groups = defaultdict(dict)
    with Path(__file__).with_name("mean_map_replay_input.tsv").open() as src:
        for r in csv.DictReader(src, delimiter="\t"):
            k = tuple(r[x] for x in ("pair","config","window"))
            j = r["start"],r["arm"]
            assert j not in groups[k]
            d = int(r["contacts"])
            x,y,m = [int(r[f"observed_{u}"])/d for u in ("X2","Y2","M")]
            base = reconstruct([int(r[f"e{i}"])/d for i in (1,2,4,8)])
            groups[k][j] = (x,y,x-y,m),base
    assert len(groups) == 8 and all(len(g) == 12 for g in groups.values())
    for key,g in sorted(groups.items()):
        for i,name in enumerate(("X2","Y2","X2-Y2","M")):
            a,b = [[100*(g[p,"near"][v][i]-g[p,"far"][v][i])
                    for p in ("A1","A2","A3","B1","B2","B3")] for v in (0,1)]
            err = [x-y for x,y in zip(a,b)]
            centre = mean(err)
            width = t.ppf(.975,5)*stdev(err)/sqrt(6)
            print(*key, name, f"observed={mean(a):+.2f}", f"reconstruction={mean(b):+.2f}",
                  f"residual={centre:+.2f} [{centre-width:+.2f}, {centre+width:+.2f}]")
if __name__ == "__main__":
    main()

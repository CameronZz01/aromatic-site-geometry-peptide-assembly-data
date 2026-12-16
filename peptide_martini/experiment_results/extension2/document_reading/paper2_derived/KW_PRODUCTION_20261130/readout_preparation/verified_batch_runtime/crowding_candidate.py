"""Count-only descriptive KW §8.4 reader, one registered window at a time.

No filesystem, trajectory, or production-read entry point. Feed only after external
technical disposition/science release. Per configuration, support and weights are
defined separately (not a four-arm or cross-configuration matched-geometry test).
Primary and shifted windows call the identical function separately; no labels are made.
"""
from fractions import Fraction
from math import sqrt
from numbers import Integral
from statistics import mean, variance

from scipy.stats import t


PARENTS = ("A1", "A2", "A3", "B1", "B2", "B3")
ARMS = ("short", "mid")
CONFIGS = ("AA_C", "AA_F")
JOINT = (6, 7, 9, 11, 13, 14, 15)
KS = tuple(range(13))  # last bin is >=12 (distinct other peptides, not contact edges)
COLUMNS = ("full_pool", "common_support", "standardized")


def _named(d, keys, where):
    if not isinstance(d, dict) or set(d) != set(keys):
        raise ValueError(f"{where}: expected exactly {keys}")


def _ints(x, length):
    v = tuple(x)
    if len(v) != length or any(isinstance(q, bool) or not isinstance(q, Integral) or q < 0 for q in v):
        raise ValueError(f"expected {length} nonnegative integer counts")
    return tuple(map(int, v))


def _fold(v):
    if len(v) not in (13, 31):
        raise ValueError("k must be top-coded 0..12 or raw 0..30")
    return tuple(v[:12]) + (sum(v[12:]),)


def arm_counts(leaf):
    """Accept a [13 or 31][16] integer histogram or an arm/window with crowd_hist.

    Bin 0 in mask space must be empty: all counts are heteropair contact-times.
    An already verified (contacts_by_k, joint_by_k) vector representation is
    also accepted. No distance-bin or geometric acceptance-band filter here.
    """
    if isinstance(leaf, dict) and "crowd_hist" not in leaf:
        _named(leaf, ("contacts_by_k", "joint_by_k"), "count vectors")
        n, m = leaf["contacts_by_k"], leaf["joint_by_k"]
        if len(n) != len(m):
            raise ValueError("count vectors use different k grids")
        n, m = _ints(n, len(n)), _ints(m, len(m))
        if any(y > x for x, y in zip(n, m)):
            raise ValueError("joint count exceeds all contacts")
        return _fold(n), _fold(m)
    if isinstance(leaf, dict) and ({"contacts_by_k", "joint_by_k"} & set(leaf)):
        raise ValueError("ambiguous duplicate crowding summaries")
    h = leaf["crowd_hist"] if isinstance(leaf, dict) else leaf
    n, m = [], []
    for row in h:
        r = _ints(row, 16)
        if r[0]:
            raise ValueError("mask 0 includes noncontacts")
        n.append(sum(r))
        m.append(sum(r[i] for i in JOINT))
    return _fold(n), _fold(m)


def _ci(v, min_n):
    """Parent-level short - mid differences, in percentage points."""
    vals = {p:float(q) for p,q in v.items()}; sample = list(vals.values())
    out = dict(n_parents=len(v), parent_deltas_pp=vals, mean_pp=None, ci95_pp=None)
    if len(v) < min_n:
        return out
    av = mean(sample)
    half = float(t.ppf(.975,len(v)-1))*sqrt(variance(sample)/len(v))
    return dict(out, mean_pp=av, ci95_pp=[av-half,av+half])


def _welch(f,c):
    if f["ci95_pp"] is None or c["ci95_pp"] is None:
        return dict(mean_pp=None, ci95_pp=None)
    x,y = list(f["parent_deltas_pp"].values()),list(c["parent_deltas_pp"].values())
    a,b = variance(x)/len(x),variance(y)/len(y)
    df = (a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1)) if a+b else None
    d = mean(x)-mean(y)
    half = float(t.ppf(.975,df))*sqrt(a+b) if df is not None else 0.
    return dict(mean_pp=d, ci95_pp=[d-half,d+half], df=df, n_F=len(x), n_C=len(y))


def _group(tree):
    _named(tree, PARENTS, "parent slots")
    tabs = {}
    for p in PARENTS:
        _named(tree[p], ARMS, p)
        tabs[p] = {a:arm_counts(tree[p][a]) for a in ARMS}
    ns = {p:{a:sum(tabs[p][a][0]) for a in ARMS} for p in PARENTS}
    common = [k for k in KS if all(tabs[p][a][0][k]>=10 for p in PARENTS for a in ARMS)]
    retained = {p:{a:sum(tabs[p][a][0][k] for k in common) for a in ARMS} for p in PARENTS}
    weights = None
    if common:
        # Normalize within the shared strata for EACH parent and arm before
        # averaging the six parents; take the elementwise min of the arm means.
        raw = {k:min(sum((Fraction(tabs[p][a][0][k],retained[p][a]) for p in PARENTS),Fraction())/6
                     for a in ARMS) for k in common}
        total = sum(raw.values(),Fraction())
        weights = {k:v/total for k,v in raw.items()}
    delta = {s:{} for s in COLUMNS}
    layers = {}
    distributions = {}
    coverage = {}
    for p in PARENTS:
        coverage[p],distributions[p] = {},{}
        for a in ARMS:
            n,_ = tabs[p][a]
            distributions[p][a] = dict(counts=list(n),fractions=[q/ns[p][a] for q in n] if ns[p][a] else None)
            coverage[p][a] = dict(all_contacts=ns[p][a], retained_contacts=retained[p][a],
                                  fraction=retained[p][a]/ns[p][a] if ns[p][a] else None)
        (s,ms),(m,mm) = (tabs[p][a] for a in ARMS)
        if ns[p]["short"] and ns[p]["mid"]:
            delta["full_pool"][p]=100*(Fraction(sum(ms),ns[p]["short"])-Fraction(sum(mm),ns[p]["mid"]))
        if common:
            delta["common_support"][p]=100*(Fraction(sum(ms[k] for k in common),retained[p]["short"])-
                                           Fraction(sum(mm[k] for k in common),retained[p]["mid"]))
            delta["standardized"][p]=100*sum(weights[k]*(Fraction(ms[k],s[k])-Fraction(mm[k],m[k])) for k in common)
    for k in KS:
        v={}
        for p in PARENTS:
            (s,ms),(m,mm)=(tabs[p][a] for a in ARMS)
            if s[k]>=100 and m[k]>=100:
                v[p]=100*(Fraction(ms[k],s[k])-Fraction(mm[k],m[k]))
        # For an unsupported individual layer give only support identities, not subset effects.
        layers[str(k)]=_ci(v,4) if len(v)>=4 else dict(n_parents=len(v),eligible_parents=list(v),parent_deltas_pp={},
                                                         mean_pp=None,ci95_pp=None)
    capped_mean_k = {p:{a:(sum(k*q for k,q in enumerate(tabs[p][a][0]))/ns[p][a] if ns[p][a] else None)
                         for a in ARMS} for p in PARENTS}
    return dict(status="COMMON_SUPPORT" if common else "NO_COMMON_SUPPORT",
                strata="0..11; 12 means >=12",
                support_k=common,
                weights=({str(k):float(weights.get(k,0)) for k in KS} if weights else None),
                distribution_by_parent=distributions,
                equal_parent_distribution={a:([mean(distributions[p][a]["fractions"][k] for p in PARENTS) for k in KS]
                                              if all(ns[p][a] for p in PARENTS) else None) for a in ARMS},
                coverage=coverage, layers=layers,columns={s:_ci(delta[s],6) for s in COLUMNS},
                capped_mean_k_by_parent=capped_mean_k,
                capped_mean_k_delta_by_parent={p:(capped_mean_k[p]["short"]-capped_mean_k[p]["mid"]
                                                  if all(ns[p][a] for a in ARMS) else None) for p in PARENTS})


def evaluate_crowding(tree):
    """One window: {AA_C/AA_F: {A1..B3: {short/mid: integer crowd_hist or leaf}}}.

    Units: all effects/intervals are percentage points; coverage, weights and
    histogram fractions are fractions. An unsupported conditional comparison
    is None, not zero. Never outputs or modifies a confirmatory label.
    """
    _named(tree,CONFIGS,"configuration slots")
    group={cfg:_group(tree[cfg]) for cfg in CONFIGS}
    f,c=group["AA_F"],group["AA_C"]
    return dict(configurations=group,
                AA_F_minus_AA_C=dict(columns={s:_welch(f["columns"][s],c["columns"][s]) for s in COLUMNS},
                                     layers={str(k):_welch(f["layers"][str(k)],c["layers"][str(k)]) for k in KS}),
                scope="descriptive only; common support and weights within each configuration; no primary decision")

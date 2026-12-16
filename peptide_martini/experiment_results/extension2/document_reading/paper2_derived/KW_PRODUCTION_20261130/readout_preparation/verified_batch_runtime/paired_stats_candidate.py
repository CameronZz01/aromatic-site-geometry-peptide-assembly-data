"""Count-only KW primary-window statistics candidate, NOT a production reader.

No paths, trajectories, file I/O, or ability to open the production batch.
Inputs must be supplied by a separately verified receipt/identity/geometry
adapter. A geometry PASS refers to the *primary* window; a terminal failure
here means the technical disposition has been closed in writing, not a
provisional failure. Never feed this function partial scientific inputs.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import isfinite, sqrt
from numbers import Integral
from statistics import mean, variance
from scipy.stats import t

CONFIGS = ("AA_F", "AA_C")
PARENTS = ("A1", "A2", "A3", "B1", "B2", "B3")
ARMS = ("short", "mid")
EXPECTED = {(c, p, a) for c in CONFIGS for p in PARENTS for a in ARMS}
FINAL = {"PASS", "FAILED_FINAL", "NOT_EVALUABLE_FINAL"}


@dataclass(frozen=True)
class Counts:
    """Integer counts: all opportunities >= contacts >= X two-site >= joint."""
    opportunities: int
    contacts: int
    x_two: int
    joint: int

    def __post_init__(self):
        v = (self.opportunities, self.contacts, self.x_two, self.joint)
        if any(isinstance(x, bool) or not isinstance(x, Integral) for x in v):
            raise ValueError("counts must be integers")
        if not v[0] >= v[1] >= v[2] >= v[3] >= 0:
            raise ValueError("counts inconsistent")

    def rate(self, metric):
        n, d = {"M": (self.joint, self.contacts),
                "S": (self.x_two, self.opportunities)}[metric]
        return Fraction(int(n), int(d)) if d else None


def _six(values):
    v = tuple(values)
    if len(v) != 6 or not all(isfinite(x) for x in v):
        raise ValueError("six finite matched-parent contrasts required")
    return v


def _interval(center, se, df):
    # Zero variance in both groups (or a constant paired sample): continuous
    # zero-width limit. No finite Welch degrees of freedom in the former case.
    half = 0.0 if se == 0 else float(t.ppf(0.975, df)) * se
    return dict(mean=center, lower=center-half, upper=center+half, df=df)


def paired_ci(values):
    v = _six(values)
    return _interval(mean(v), sqrt(variance(v)/6), 5)


def welch_ci(f, c):
    f, c = _six(f), _six(c)
    a, b = variance(f)/6, variance(c)/6
    df = (a+b)**2 / (a*a/5 + b*b/5) if a+b else None
    return _interval(mean(f)-mean(c), sqrt(a+b), df)


def classify(metric, lo, hi):
    if not (isfinite(lo) and isfinite(hi) and lo <= hi):
        raise ValueError("invalid interval; do not label missing data")
    if metric == "delta_S_gap":
        if -1.0 < lo and hi < 1.0:
            return "similar"
        return "not similar" if hi < -1.0 or lo > 1.0 else "unresolved"
    delta, small, positive = {"delta_M": (5.0, "within tolerance", "positive response"),
                              "D": (5.5, "convergent", "apart")}[metric]
    if -delta < lo and hi < delta:
        return small
    return positive if lo > 0 else "reversed" if hi < 0 else "unresolved"


def evaluate(dispositions, counts, window="primary"):
    """Evaluate one batch after written technical disposition of ALL 24.

    Keys are (configuration, canonical parent slot, arm). Callers supply
    status PENDING or a FINAL value per key; missing entries are pending.
    counts may be None until joint release. No numerical output if pending.
    Failed primary geometry or technical disqualification blocks that
    configuration, even for 'shift'. Shift never yields primary labels.
    """
    if window not in ("primary", "shift"):
        raise ValueError("unsupported window")
    if set(dispositions)-EXPECTED or set(dispositions.values())-(FINAL|{"PENDING"}):
        raise ValueError("unknown slot or disposition")
    missing = sorted(k for k in EXPECTED if dispositions.get(k) not in FINAL)
    if missing:
        return dict(status="pending", pending=missing, configuration=None, cross=None)
    if counts is None or set(counts)-EXPECTED:
        raise ValueError("closed batch requires explicit valid count mapping")
    # Unavailable arms never need to be read. Reject numbers attached to an
    # unavailable arm, and never mistake a missing scientific input for zero.
    if any(dispositions[k] != "PASS" for k in counts):
        raise ValueError("counts supplied for unusable arm")
    if any(not isinstance(v, Counts) for v in counts.values()):
        raise ValueError("unvalidated counts")
    valid, result = {}, {}
    for cfg in CONFIGS:
        terms = {}
        for p in PARENTS:
            for a in ARMS:
                k = cfg,p,a
                if dispositions[k] != "PASS":
                    terms[k] = dispositions[k]
                elif k not in counts:
                    # Missing required count packet is an engineerable input
                    # error, not a scientific zero, failure, or subset read.
                    raise ValueError(f"missing counts for usable arm: {k}")
                elif window == "primary" and not counts[k].contacts:
                    # Even if a caller supplied PASS for this contradictory
                    # record, the mandatory contact-conditional geometry
                    # gate in the PRIMARY window could not have passed.
                    terms[k] = "ZERO_DENOMINATOR"
        if terms:
            result[cfg] = dict(status="not interpretable", issues=list(terms.items()))
            continue
        valid[cfg] = {}
        metrics = {"delta_M":"M", "delta_S":"S"}
        out = {}
        for key, metric in metrics.items():
            empty = [(cfg,p,a) for p in PARENTS for a in ARMS
                     if counts[cfg,p,a].rate(metric) is None]
            if empty:
                # Descriptive shifted-window M may lack support while S,
                # marginalized over all opportunities, remains estimable.
                out[key] = dict(status="not estimable", missing_denominators=empty)
                continue
            v = [float(100*(counts[cfg,p,"short"].rate(metric)
                            - counts[cfg,p,"mid"].rate(metric))) for p in PARENTS]
            inter = paired_ci(v)
            valid[cfg][metric] = v
            out[key] = dict(by_parent=dict(zip(PARENTS,v)), **inter)
            if window == "primary" and metric == "M":
                out[key]["label"] = classify(key, inter["lower"], inter["upper"])
        result[cfg] = dict(status="estimated", **out)
    if len(valid) != 2:
        cross = dict(status="not interpretable")
    else:
        cross = dict(status="estimated")
        for key, metric in (("D","M"), ("delta_S_gap","S")):
            if any(metric not in valid[c] for c in CONFIGS):
                cross[key] = dict(status="not estimable")
                continue
            inter = welch_ci(valid["AA_F"][metric],valid["AA_C"][metric])
            if window == "primary":
                inter["label"] = classify(key, inter["lower"], inter["upper"])
            cross[key] = inter
    return dict(status="closed", configuration=result, cross=cross)

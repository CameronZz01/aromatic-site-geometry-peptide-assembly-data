"""KW count-only candidate kernel. Never opens trajectory or reference arrays."""
from collections import Counter
from numbers import Integral

GROUPS = {"single": (1, 2, 4, 8), "SDX": (5, 10), "SDY": (3, 12),
          "NB": (6, 9), "E3": (7, 11, 13, 14), "E4": (15,)}


def ratio(n, d):
    return n / d if d else None


def measure(histogram, opportunities):
    """histogram[0] is no contact. A frame count is not an independent sample."""
    h = tuple(histogram)
    if (len(h) != 16 or any(not isinstance(x, Integral) or isinstance(x, bool) or x < 0 for x in h)
            or not isinstance(opportunities, Integral) or isinstance(opportunities, bool)
            or opportunities < 0 or sum(h) != opportunities):
        raise ValueError("Need exact nonnegative counts for masks 0..15 and all pair opportunities")
    groups = {name: sum(h[m] for m in masks) for name, masks in GROUPS.items()}
    n_contact = opportunities - h[0]
    n_M = groups["NB"] + groups["E3"] + groups["E4"]
    n_joint_bridges = groups["E3"] + groups["E4"]
    n_R = groups["SDX"] + n_joint_bridges
    n_X2 = groups["SDX"] + n_M
    n_Y2 = groups["SDY"] + n_M
    events = (h[5] + h[7] + h[13] + h[15], h[10] + h[11] + h[14] + h[15])
    return dict(opportunities=opportunities, contacts=n_contact, counts=groups,
                f=ratio(n_contact, opportunities), M=ratio(n_M, n_contact), fM=ratio(n_M, opportunities),
                S=ratio(n_X2, opportunities), partner_two_sites=ratio(n_Y2, n_contact),
                R_den=n_R, R=ratio(n_joint_bridges, n_R), b_den=n_X2, b=ratio(n_M, n_X2),
                bridge_by_pair=dict(SDX_0=h[5], SDX_1=h[10], E3_0=h[7]+h[13],
                                    E3_1=h[11]+h[14], E4_both=h[15]),
                bridge_event_counts=events, bridge_event_fraction_0=ratio(events[0], sum(events)))


def selftest():
    assert Counter(m for group in GROUPS.values() for m in group) == Counter(range(1, 16))
    for mask in range(16):
        h = [int(mask == i) for i in range(16)]
        row = measure(h, 1)
        x = {k // 2 for k in range(4) if mask & (1 << k)}
        y = {k % 2 for k in range(4) if mask & (1 << k)}
        assert row["contacts"] == bool(mask)
        assert row["fM"] == (len(x) == len(y) == 2)
        assert row["S"] == (len(x) == 2)
        assert row["bridge_event_counts"] == tuple(int(all(mask & (1 << j) for j in (k, k+2))) for k in (0, 1))
    h = [0] * 16
    h[0], h[5], h[6], h[7], h[15] = 5, 1, 2, 1, 1
    r = measure(h, 10)
    assert r["R"] == 2/3 and r["b"] == 4/5 and r["M"] == 4/5
    assert r["bridge_event_counts"] == (3, 1)
    assert measure([1] + 15*[0], 1)["M"] is None
    empty_bridge = measure([int(i == 6) for i in range(16)], 1)
    assert empty_bridge["R"] is None and empty_bridge["b"] == 1
    for bad_hist, bad_n in ((h, 9), (h[:-1], 10), ([-1] + h[1:], 4), ([True] + 15*[0], 1)):
        try:
            measure(bad_hist, bad_n)
        except ValueError:
            continue
        raise AssertionError("Invalid histogram accepted")
    print("KW_CANDIDATE: all 16 masks, roles, R/b, noncontact, zero denominators and invalid counts passed; no trajectory read")


if __name__ == "__main__":
    selftest()

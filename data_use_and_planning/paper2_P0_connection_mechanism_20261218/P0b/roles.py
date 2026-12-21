"""Per-frame undirected edge roles; no trajectory access."""
from random import Random

BRIDGE, BIG, CYCLE, TRIANGLE = 1, 2, 4, 8


def classify(n, codes):
    """Return role masks in input order for a simple graph encoded by i*n+j, i<j."""
    adj = [set() for _ in range(n)]
    pairs = [divmod(int(c), n) for c in codes]
    for x, y in pairs:
        adj[x].add(y)
        adj[y].add(x)

    # DFS lowlinks. A bridge child and its descendants form one side of
    # the cut; the complement is local to this connected component.
    seen = [0] * n
    tick = 0
    bridge = {}

    def visit(x, parent):
        nonlocal tick
        tick += 1
        seen[x] = low = tick
        size = 1
        for y in adj[x]:
            if y == parent:
                continue
            if seen[y]:
                low = min(low, seen[y])
            else:
                below, count = visit(y, x)
                size += count
                low = min(low, below)
                if below > seen[x]:
                    cuts.append((min(x, y), max(x, y), count))
        return low, size

    for root in range(n):
        if not seen[root] and adj[root]:
            cuts = []
            _, component = visit(root, -1)
            for x, y, side in cuts:
                bridge[x, y] = BRIDGE | (BIG if min(side, component - side) >= 8 else 0)
    return [bridge.get((x, y), CYCLE) | (0 if adj[x].isdisjoint(adj[y]) else TRIANGLE)
            for x, y in pairs]


def oracle(n, codes):
    """Small-graph check: literally delete each edge and search from both ends."""
    adj = [set() for _ in range(n)]
    for c in codes:
        x, y = divmod(int(c), n)
        adj[x].add(y)
        adj[y].add(x)

    def reach(start):
        group = {start}
        todo = [start]
        while todo:
            for z in adj[todo.pop()]:
                if z not in group:
                    group.add(z)
                    todo.append(z)
        return group

    out = []
    for c in codes:
        x, y = divmod(int(c), n)
        adj[x].remove(y)
        adj[y].remove(x)
        left = reach(x)
        if y in left:
            out.append(CYCLE | (TRIANGLE if adj[x] & adj[y] else 0))
        else:
            out.append(BRIDGE | (BIG if min(len(left), len(reach(y))) >= 8 else 0))
        adj[x].add(y)
        adj[y].add(x)
    return out


def test_roles():
    # Separated paths of sizes 16 and 15, triangle, square and isolates.
    n = 40
    e = [(i, i + 1) for i in range(30) if i != 15]
    e += [(31, 32), (32, 33), (31, 33), (34, 35), (35, 36), (36, 37), (34, 37)]
    cs = [x * n + y for x, y in e]
    expected = [BRIDGE] * 29 + [CYCLE | TRIANGLE] * 3 + [CYCLE] * 4
    expected[7] |= BIG
    if classify(n, cs) != expected or oracle(n, cs) != expected:
        raise ValueError("path threshold or cycles")
    r = Random(20261218)
    for k in range(100):
        n = r.randrange(2, 42)
        p = (0, .03, .08, .12, .25)[k % 5]
        cs = [x*n+y for x in range(n) for y in range(x+1, n) if r.random() < p]
        if classify(n, cs) != oracle(n, cs):
            raise ValueError(("random graph", k))
    if classify(600, [i*600+i+1 for i in range(599)]).count(BRIDGE | BIG) != 585:
        raise ValueError("long chain")
    return 102


if __name__ == "__main__":
    print(test_roles(), "graphs OK")

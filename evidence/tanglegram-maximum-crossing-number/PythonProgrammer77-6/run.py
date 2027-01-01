"""Independent check of the lower witness. PythonProgrammer77 using OpenAI Codex."""

from collections import Counter
from itertools import product
from math import comb
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

L = (
    (
        (((10, (4, 3)), (7, (5, 1))), ((9, 0), ((8, 2), 6))),
        (((21, (15, 13)), (19, 12)), (((20, 11), 17), ((18, 14), 16))),
    ),
    (
        (((32, 25), (29, (27, 22))), ((31, (28, 24)), (30, (26, 23)))),
        (((43, (39, 33)), (40, (37, 35))), ((42, (38, 34)), (41, 36))),
    ),
)
R = (
    (
        (((0, 33), (11, 22)), ((1, 34), (12, 23))),
        (((2, 35), (13, 24)), ((3, 36), (14, 25))),
    ),
    (
        (((4, 37), (15, 26)), (((5, 38), (16, 27)), ((6, 28), (17, 39)))),
        (
            (((7, 29), (18, 40)), ((8, 30), (19, 41))),
            (((9, 31), (20, 42)), ((10, 32), (21, 43))),
        ),
    ),
)


def index(tree):
    sides = []

    def visit(t):
        if isinstance(t, int):
            return [t]
        a, b = map(visit, t)
        sides.append((set(a), set(b)))
        return a + b

    labels = visit(tree)
    assert sorted(labels) == list(range(len(labels))) and len(sides) == len(labels) - 1
    return sides


def signed_edges(a, b):
    d = len(a)
    assert d == len(b)
    out = []
    for i, (l, r) in enumerate(a):
        for j, (s, t) in enumerate(b):
            h = len(l & s) * len(r & t) - len(l & t) * len(r & s)
            if h:
                out.append((i, j + d, h))
    return out


def cover(edges):
    to_fix = []
    while edges:
        deg = Counter(v for i, j, _ in edges for v in (i, j))
        p = max(deg, key=deg.get)
        to_fix.append(p)
        edges = [(i, j, h) for i, j, h in edges if p != i and p != j]
    return to_fix


def counts(left, right):
    a, b = map(index, (left, right))
    edges = signed_edges(a, b)
    n = len(a) + 1
    base = cover(edges)
    print("Fixed signs", base)
    free = set(range(2 * n - 2)) - set(base)
    N = comb(n, 2)
    dist = Counter()
    maximizer = {}
    best = -N - 1
    for word in product((-1, 1), repeat=len(base)):
        signs = dict(zip(base, word))
        shift = 0
        linear = {v: 0 for v in free}
        for i, j, h in edges:
            assert i in signs or j in signs
            if i in free:
                linear[i] += h * signs[j]
            elif j in free:
                linear[j] += h * signs[i]
            else:
                shift += h * signs[i] * signs[j]
        mx = shift + sum(map(abs, linear.values()))
        if mx > best:
            best = mx
            maximizer = signs | {i: (1 if h >= 0 else -1) for i, h in linear.items()}
        assert (N - mx) % 2 == 0
        rows = {(N - mx) // 2: 1}
        for coeff in linear.values():
            new = Counter(rows)
            for k, v in rows.items():
                new[k + abs(coeff)] += v
            rows = new
        dist.update(rows)
    assert sum(dist.values()) == 1 << (2 * n - 2)
    assert 0 <= min(dist) <= max(dist) <= N
    assert all(dist[N - i] == dist[i] for i in dist)
    assert sum((N - 2 * i) ** 2 * z for i, z in dist.items()) == sum(
        h * h for _, _, h in edges
    ) * sum(dist.values())

    def order(t, offset):
        if isinstance(t, int):
            return [t], offset
        l, p = order(t[0], offset)
        r, q = order(t[1], p)
        return (l + r if maximizer[q] == 1 else r + l), q + 1

    l, k = order(left, 0)
    r, end = order(right, k)
    assert end == 2 * n - 2
    print("Optimal orders", l, r)
    inv = sum(r.index(x) > r.index(y) for j, y in enumerate(l) for x in l[:j])
    assert inv == min(dist) == (N - best) // 2
    return dist


if __name__ == "__main__":
    assert len(index(L)) == len(index(R)) == 43
    print("L", str(L).replace(" ", "") + ";")
    print("R", str(R).replace(" ", "") + ";")
    print("Matching", [(i, i) for i in range(44)])
    dist = counts(L, R)
    assert min(dist) == 428
    print("Min, max, support size", min(dist), max(dist), len(dist))
    print("multiplicity", dist[428])
    assert set(dist) == set(range(428, 519)) and dist[428] == 17989632
    print(json.dumps({"interval": [str(min(dist))] * 2}))

"""Exact bit planes, LSB first. Check every wire, including untouched inputs."""

from math import gcd
from composicion_lineal import planes, simulate
from speculum_rapido import expected, traversal


def validate(row, w):
    if len(row) != 6:
        raise ValueError(row)
    D = None
    for a, b, c in (row[:3], row[3:]):
        if not (
            0 < a <= c < 1 << w
            and -a < b <= a
            and (a < c or b >= 0)
            and gcd(a, b, c) == 1
        ):
            raise ValueError(row)
        if D is not None and D != 4 * a * c - b * b:
            raise ValueError(row)
        D = 4 * a * c - b * b
    return D


def audit(model, rows, gates=None):
    if not __debug__ or not rows:
        raise ValueError("require assertions and cases")
    w = model.w
    for row in rows:
        validate(row, w)
    W = model.plan()[0]
    ref = [expected(row) for row in rows]
    n = 2 * w + 5
    inputs = sum((planes(v, k) for v, k in zip(zip(*rows), [w, w + 1, w] * 2)), [])
    outputs = sum((planes(v, n) for v in zip(*(r[2] for r in ref))), [])
    init = inputs + [((1 << len(rows)) - 1) * (i % 2) for i in range(3 * n)]
    if gates is None:
        q = init + [0] * (W - len(init))
        goal = q[:]
        for i, b in enumerate(outputs, len(inputs)):
            goal[i] ^= b
        mask = (1 << len(rows)) - 1
        for name, p, seq, rev in model.groups():
            for g in traversal(seq, rev):
                q[p[g[-1]]] ^= (
                    mask
                    if len(g) == 1
                    else q[p[g[0]]] if len(g) == 2 else q[p[g[0]]] & q[p[g[1]]]
                )
        if q != goal:
            i = next(i for i in range(W) if q[i] != goal[i])
            raise AssertionError((i, rows[len(rows) - (q[i] ^ goal[i]).bit_length()]))
        result = model.audit(rows[:64])
        stats = {k: result[k] for k in ("W", "X", "CX", "CCX", "D", "Dccx")}
    else:
        stats = dict(
            zip(
                ("W", "X", "CX", "CCX", "D"),
                simulate(
                    W,
                    gates,
                    dict(enumerate(init)),
                    dict(enumerate(outputs, len(inputs))),
                    len(rows),
                ),
            )
        )
    return dict(w=w, pairs=len(rows), common=sum(t[0] > 1 for t in ref), **stats)

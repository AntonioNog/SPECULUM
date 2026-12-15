"""Resource accounting without emitting one QASM line per gate."""

from collections import Counter
from nucomp_lineal import Nucomp, Speculum
from speculum_rapido import costs


def nucomp_cost(w):
    """Exact CCX inventory, including uncomputation, independent of the cutoff."""
    u = w + w.bit_length() + 4
    j = 2 * u + w + 2
    n = w + 3
    N = 2 * w + 6
    mul = [(u, u), (2 * u, w + 1), (u, w + 1), (w + 1, w + 1)]
    mul += 3 * [(w + 1, n), (w + 1, n), (N, n), (2 * w + 2, n), (2 * w + 2 + n, n)]
    div = 2 * [(w + 1, w)] + [(w + 1, j + 1)] + 3 * [(w + 1, N)]
    return dict(
        bezout=2 * (4 * w * (29 * u + 4 * w + 9) + 2 * w * (3 * w - 2)),
        reducer=14 * N * (45 * (N + 5) + 12),
        partial=2 * (6 * w + 2) * (26 * w + 80),
        mul=4 * sum((a + 2) * (b + 1) for a, b in mul),
        div=4 * sum(a * (b + 2) for a, b in div),
        add=4
        * (
            2 * (w + 2)
            + w
            + u
            + (2 * u + w + 1)
            + (j + w + 1)
            + 3 * (N + (2 * w + 2 + 2 * n))
            + 2 * n
            + 3 * N
        )
        + 2 * (2 * w - 1),
    )


def recursos(model):
    w = model.w
    W = model.plan()[0]
    total = Counter()
    blocks = Counter()
    last = None
    for name, p, seq, rev in model.groups():
        if seq is not last:
            count = Counter(map(len, seq))
            last = seq
        total.update(count)
        blocks[name] += count[3]
    if isinstance(model, Nucomp):
        assert blocks == nucomp_cost(w), (blocks, nucomp_cost(w))
        assert W == 369 * w + 38 * w.bit_length() + 1113
    else:
        assert (W, total[3]) == costs(w, model.shared)
    return dict(
        w=w,
        W=W,
        scratch=W - sum(model.signature.values()),
        X=total[1],
        CX=total[2],
        CCX=total[3],
        CCX_blocks=dict(blocks),
    )


if __name__ == "__main__":
    import sys, json

    for w in map(int, sys.argv[1:] or [4, 5, 16, 32, 64]):
        for model in (Speculum(w, shared=True), Nucomp(w)):
            print(
                json.dumps(dict(model=type(model).__name__, **recursos(model))),
                flush=True,
            )

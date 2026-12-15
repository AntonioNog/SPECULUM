"""NUCOMP via partial Euclid and a Gram matrix, using the R+ gate primitives.
The public cutoff is a scheduling choice. No table of class products.
"""

from math import isqrt
from dataclasses import dataclass
from speculum_rapido import Speculum, compile_composition, compile_reducer, I, traversal


def fourth_root(D):
    if D <= 0:
        raise ValueError("D must be positive")
    return isqrt(isqrt(D))


def euclid(w, limit, x, y, X, Y, new, copy, add, flush, ops, Z, one, emit):
    # Current basis (x,X),(y,Y). S,J are shifted copies of the second row.
    S, J = copy(y), copy(Y)
    pos = new(w + 1)
    down, parity = new(2)
    emit([(pos[0],)])
    flush()
    rounds = 6 * w + 2
    flags = new(5 * rounds)
    grow, enter, take, drop, swap = flags[:5]
    pool = new(12 * len(x) + 16)
    scratch = iter(pool)
    g = []

    def bit(*terms):
        v = next(scratch)
        for t in terms:
            if isinstance(t, int):
                g.append((t, v))
            elif t[0] == t[1]:
                g.append((t[0], v))
            else:
                g.append((*t, v))
        return v

    def inv(t):
        return bit(one, t)

    def lt(a, b):
        borrow = Z
        for i, j in zip(a, b):
            v = inv(i)
            borrow = bit(v, (bit(v, j), bit(v, borrow)))
        return borrow

    cut = [one if (limit >> i) & 1 else Z for i in range(len(y))]
    live = bit((inv(down), lt(cut, y)))
    up = bit((live, inv(lt(x, [Z] + S[:-1]))))
    predicates = [
        up,
        bit(live, up),
        bit((down, inv(lt(x, S)))),
        bit((down, inv(pos[0]))),
        bit((down, pos[0])),
    ]
    emit(g + list(zip(predicates, flags[:5])) + g[::-1])

    def cs(h, a, b):
        return [(a, b), (h, b, a), (a, b)]

    def shift(h):
        seq = []
        for v in (S, J, pos):
            for i in range(len(v) - 1, 0, -1):
                seq.extend(cs(h, v[i - 1], v[i]))
        seq.append((h, J[-1], J[0]))
        return seq

    emit(shift(grow))
    add(S, x, True, take)
    add(J, X, True, take)
    emit(shift(drop)[::-1])
    uncopy = [(swap, i, j) for i, j in zip(y + Y, S + J)]
    emit(uncopy)
    for i, j in zip(x + X, y + Y):
        emit(cs(swap, i, j))
    emit(uncopy + [(swap, parity), (swap, down), (enter, down)])
    flush()
    _, seq, _, _ = ops.pop()

    def rows(rev):
        for i in traversal(range(rounds), rev):
            yield I(flags[5 * i : 5 * i + 5])

    ops.append(("partial", seq, flags[:5], rows))
    return parity


def build(limit, env, emit):
    w = env["w"]
    new, copy, add, ext, mul, divide, negif, flush = [
        env[k] for k in "new copy add ext mul divide negif flush".split()
    ]
    p, q, T, b, c, d, Z, one, dest = [env[k] for k in "p q T b c d Z one dest".split()]
    j = 2 * env["u"] + w + 2
    biased = copy(ext(T, j + w + 1, True))
    add(ext([Z] * j + q, len(biased)), biased)
    _, k = divide(biased, q, j + 1)
    n = w + 3
    x, y = copy(ext(q, n)), copy(ext(k, n))
    X, Y = new(n), copy([one] * n)
    parity = euclid(
        w, limit, x, y, X, Y, new, copy, add, flush, env["ops"], Z, one, emit
    )
    # Positive definite Q(r,t) = p*r*r - b*r*t + c*d*t*t.
    dc = mul(d + [Z], c + [Z])
    N = 2 * w + 6

    def norm(r, t):
        # Horner: (p*r-b*t)*r+(dc*t)*t
        h = ext(mul(p + [Z], r), 2 * w + 6, True)
        h = copy(h)
        add(ext(mul(b, t), len(h), True), h, True)
        v = mul(h, r)
        z = mul(mul(dc, t), t)
        add(ext(v, len(z), True), z)
        return divide(z, q, N, True)[0]

    A = norm(y, Y)
    C = norm(x, X)
    r, t = copy(x), copy(X)
    add(y, r)
    add(Y, t)
    B = norm(r, t)
    add(A, B, True)
    add(C, B, True)
    emit([(parity,)])  # remainder first, then previous row
    B = negif(B, parity)
    port = 2 * w + 5
    m, width, reducer = compile_reducer(N, general=True, port=port)
    src = copy(ext(A, m) + ext(B, m, True) + ext(C, m))
    out = []
    for i in range(3):
        out += dest[i * port : (i + 1) * port] + new(m - port)
    mapping = src + out + new(width - 6 * m)
    return src, m, mapping, reducer


@dataclass(frozen=True)
class Nucomp(Speculum):
    limit: int | None = None

    def __post_init__(self):
        super().__post_init__()
        if self.name != "composition" or self.shared:
            raise ValueError("private banks only")
        if self.limit is not None and not 1 <= self.limit < 1 << (self.w + 2):
            raise ValueError("cutoff")

    def plan(self):
        limit = self.limit or 1 << (self.w // 2)
        return compile_composition(
            self.w, partial=lambda env, emit: build(limit, env, emit)
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("w", type=int, nargs="?", default=4)
    parser.add_argument("--limit", type=int)
    a = parser.parse_args()
    print(Nucomp(a.w, limit=a.limit).audit())

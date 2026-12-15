"""Clean in-place translation on the closed fixed-discriminant domain."""

from math import gcd, isqrt
from speculum_rapido import Speculum, expected
from nucomp_lineal import Nucomp
from simulador import validate, planes, simulate


def conjugate(w, start, base):
    # b -> -b unless a=b or a=c. Equality tests are evaluated on each
    # side of the involution, whose boundary membership is unchanged.
    a = list(range(start, start + w))
    b = list(range(start + w, start + 2 * w + 1))
    c = list(range(start + 2 * w + 1, start + 3 * w + 1))
    zero, enable = base, base + 1

    def equal(left, right, dest):
        tmp = list(range(base + 4, base + 4 + len(left)))
        v = base + 4 + len(left)
        seq = []
        for x, y, z in zip(left, right, tmp):
            seq.extend([(x, z), (y, z), (z,)])
        p = tmp[0]
        for z in tmp[1:]:
            seq.append((p, z, v))
            p = v
            v += 1
        return seq + [(p, dest)] + seq[::-1]

    l, r = base + 2, base + 3
    eq = equal(a + [zero], b, l) + equal(a, c, r) + [(l,), (r,)]
    pred = eq + [(l, r, enable)] + eq[::-1]
    # Complement and add 1 with Cuccaro on a clean word holding enable.
    t = list(range(base + 4, base + 4 + len(b)))
    add = [(enable, t[0])]
    triples = list(zip(t, b, [zero] + t[:-1]))
    for x, y, z in triples:
        add.extend([(x, y), (x, z), (z, y, x)])
    for x, y, z in reversed(triples):
        add.extend([(z, y, x), (x, z), (z, y)])
    add.append((enable, t[0]))
    return pred + [(enable, x) for x in b] + add + pred


def gates(model):
    """(x,g,0) -> (x*g,g,0). Requires all reduced c to fit w."""
    w = model.w
    m = 3 * w + 1
    n = 2 * w + 5
    W = model.plan()[0]
    base = 2 * m + 3 * n
    assert base + 2 * w + 8 < W

    def toggle():
        # The generator touches each destination only once, by CX.
        offset = 0
        dest = {}
        for j, size in enumerate((w, w + 1, w)):
            for i in range(size):
                dest[2 * m + j * n + i] = 2 * m + offset + i
            offset += size
        seen = set()
        for gate in model.gates():
            if any(2 * m <= z < base for z in gate[:-1]):
                raise ValueError("destination read")
            z = gate[-1]
            if 2 * m <= z < base:
                assert len(gate) == 2 and z not in seen
                seen.add(z)
                if z in dest:
                    yield gate[0], dest[z]
            else:
                yield gate
        assert len(seen) == 3 * n

    yield from toggle()
    for i in range(m):
        j = 2 * m + i
        yield i, j
        yield j, i
        yield i, j
    inv = conjugate(w, m, base)
    yield from inv
    yield from toggle()
    yield from reversed(inv)


def classes(D):
    if D < 3 or D % 4 not in (0, 3):
        raise ValueError(D)
    for a in range(1, isqrt(D // 3) + 1):
        for b in range(1 - a, a + 1):
            c, r = divmod(D + b * b, 4 * a)
            if not r and a <= c and (a < c or b >= 0) and gcd(a, b, c) == 1:
                yield a, b, c


def audit_group(model, Ds):
    w = model.w
    rows = []
    target = []
    for D in Ds:
        if D >= 1 << w:
            raise ValueError("use w >= bit_length(D)")
        fs = list(classes(D))
        assert fs
        for g in fs:
            image = set()
            for x in fs:
                row = x + g
                assert validate(row, w) == D
                product = expected(row)[2]
                image.add(product)
                rows.append(row)
                target.append(product + g)
            assert image == set(fs)

    def pack(rs):
        return sum((planes(v, k) for v, k in zip(zip(*rs), [w, w + 1, w] * 2)), [])

    inp = pack(rows)
    diff = [a ^ b for a, b in zip(inp, pack(target))]
    stats = simulate(
        model.plan()[0],
        gates(model),
        dict(enumerate(inp)),
        dict(enumerate(diff)),
        len(rows),
    )
    print(type(model).__name__, w, len(Ds), len(rows), stats, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for w in (5, 7):
        Ds = [D for D in range(3, 1 << w) if D % 4 in (0, 3)]
        for m in (Speculum(w, shared=True), Nucomp(w)):
            audit_group(m, Ds)

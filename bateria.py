"""Deterministic stress corpus. Separate the 2048-bit discriminant witness."""

from random import Random
from math import gcd
from simulador import validate, audit
from nucomp_lineal import Nucomp, Speculum


def corpus(w):
    r = Random(57123 + w)
    H = 1 << w
    t = H - 2
    rows = dict.fromkeys(
        [
            (t, 0, t + 1) * 2,
            (t, 2, t + 1) * 2,
            (t, -2, t + 1) * 2,
            (t, 1, t + 1, t, -1, t + 1),
            (1, 0, t, 2, 0, t // 2),
            (6, 1, 7) * 2,
        ]
    )
    # Consecutive coprime leaders near the maximal width.
    h = H - 1
    rows[(h - 3, 1, h, h - 2, 3, h - 1)] = None
    while len(rows) < 1024:
        a = r.randrange(H // 4, H - 1)
        c = r.randrange(a + 1, H)
        b = r.choice([0, 1, a, 1 - a, r.randrange(1 - a, a)])
        if gcd(a, b, c) != 1:
            continue
        f = -b if b != a and r.randrange(2) else b
        rows[a, b, c, a, f, c] = None
    while len(rows) < 4096:
        a, e = [r.randrange(H // 8, H // 4) for _ in range(2)]
        if gcd(a, e) != 1:
            continue
        b = r.randrange(1 - a, a)
        f = r.randrange(1 - e, e)
        if (b - f) % 2:
            continue
        diff = (b * b - f * f) // 4
        c = (diff * pow(a, -1, e)) % e + r.randrange(1, 4) * e
        g = (a * c - diff) // e
        if a < c < H and e < g < H and gcd(a, b, c) == gcd(e, f, g) == 1:
            rows[a, b, c, e, f, g] = None
    return list(rows)


if __name__ == "__main__":
    for w in (16, 32, 64):
        rows = corpus(w)
        for model in (Speculum(w, shared=True), Nucomp(w)):
            print(model, audit(model, rows), flush=True)

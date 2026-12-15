"""Witness with 403 strict descents of the centered product."""

from math import gcd
from speculum_rapido import expected

w = 1024
H = 2**1023


def valid(a, b, c):
    return 0 < a <= c < 2**w and -a < b <= a and (a < c or b >= 0) and gcd(a, b, c) == 1


def long_pair():
    """Reconstruct a product by 403 inverse descents from an exact terminal form."""
    from math import isqrt

    a, e = H - 1, H - 2
    A = a * e
    B = 2 * (isqrt(2 * A * A) - A) + 284 * H // 257
    C = B**2 // (4 * A) + 1
    D = 4 * A * C - B**2
    assert D.bit_length() == 2048
    # Compute terminal coefficients by a single change of basis.
    qs = [0] + [2 * (-1) ** (i + 1) for i in range(1, 402)] + [-3, -1]
    p, q, r, s = 1, 0, 0, 1
    for i, k in enumerate(qs):
        q += p * k
        s += r * k
        if i < 403:
            p, q, r, s = q, -p, s, -r
    assert p * s - q * r == 1
    x = A * p * p + B * p * r + C * r * r
    y = 2 * A * p * q + B * (p * s + q * r) + 2 * C * r * s
    z = A * q * q + B * q * s + C * s * s
    assert -x < y <= x <= z
    for i in range(403, -1, -1):
        k = qs[i]
        if i < 403:
            x, y, z = z, -y, x
            assert x > z
        assert -x < y <= x
        y, z = y - 2 * k * x, z - k * y + k * k * x
        assert 4 * x * z - y * y == D
    assert (x, y, z) == (A, B, C)

    def split(t):
        b = (y + t - 1) % (2 * t) - t + 1
        c, rem = divmod(D + b * b, 4 * t)
        assert not rem and valid(t, b, c)
        return t, b, c

    row = split(a) + split(e)
    assert expected(row)[:2] == (1, (A, B, C))
    return row


if __name__ == "__main__":
    from nucomp_lineal import Nucomp, Speculum, fourth_root
    from simulador import validate

    row = long_pair()
    D = validate(row, 1024)
    a, b, c = expected(row)[1]
    steps = 0
    while a > c:
        a, b = c, -b
        b = (b + a - 1) % (2 * a) - a + 1
        c = (D + b * b) // (4 * a)
        steps += 1
    assert steps == 403
    print("D bits", D.bit_length(), "centered descents", steps, flush=True)
    for model in (Speculum(w, shared=True), Nucomp(w, limit=fourth_root(D))):
        t = model.audit([row])
        print(
            type(model).__name__,
            {k: t[k] for k in ("w", "W", "X", "CX", "CCX", "D", "Dccx")},
            flush=True,
        )

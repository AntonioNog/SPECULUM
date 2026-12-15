"""Exact unitary baseline. No relative phases or measurement-based erasure."""

import cmath


def decompose(gates):
    for g in gates:
        if len(g) < 3:
            yield ("x" if len(g) == 1 else "cx", *g)
            continue
        a, b, c = g
        yield from [
            ("h", c),
            ("cx", b, c),
            ("tdg", c),
            ("cx", a, c),
            ("t", c),
            ("cx", b, c),
            ("tdg", c),
            ("cx", a, c),
            ("t", b),
            ("t", c),
            ("h", c),
            ("cx", a, b),
            ("t", a),
            ("tdg", b),
            ("cx", a, b),
        ]


def check():
    seq = list(decompose([(0, 1, 2)]))
    assert sum(g[0] in ("t", "tdg") for g in seq) == 7
    err = 0
    for i in range(8):
        a = [complex(k == i) for k in range(8)]
        for op, *g in seq:
            z = 1 << g[-1]
            if op == "cx":
                a = [a[j ^ z if j >> g[0] & 1 else j] for j in range(8)]
            elif op == "h":
                a = [
                    (a[j ^ z] + (-1 if j & z else 1) * a[j]) / 2**0.5 for j in range(8)
                ]
            else:
                phase = cmath.exp((1 if op == "t" else -1) * 1j * cmath.pi / 4)
                a = [v * phase if j & z else v for j, v in enumerate(a)]
        target = i ^ 4 if (i & 3) == 3 else i
        err = max(err, max(abs(z - (j == target)) for j, z in enumerate(a)))
    assert err < 1e-12
    return err


if __name__ == "__main__":
    print("CCX 7T, 6CX, 2H. Matrix max error", check())

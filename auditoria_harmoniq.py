"""Auditoría exhaustiva de los generadores contra HarmoniQ.

Ejecuta desde la raíz del repositorio:  python3 auditoria_harmoniq.py
Requiere HarmoniQ:  pip install harmoniq
"""

from math import isqrt

import composicion_lineal as v1
import grupos_de_clases as gc
import speculum_rapido as rp

import e2  # noqa: E402  (grupos_de_clases ya puso historico/ en la ruta)


def pack(rows, widths):
    return sum((v1.planes(col, n) for col, n in zip(zip(*rows), widths)), [])


def check(w, variant, rows, answers):
    size = gc.resources(w, variant)
    reduction = variant == "reduction"
    n = w + 5 if reduction else 2 * w + 5
    src = pack(rows, [n] * 3 if reduction else [w, w + 1, w] * 2)
    target = pack(answers, [n] * 3)
    mask = [((1 << len(rows)) - 1) * (i % 2) for i in range(len(target))]
    zeros = [0] * (size.wires - len(src) - len(mask))
    got = gc.ReversiblePermutationEngine().run_stream(
        size.wires, gc.gate_stream(w, variant), src + mask + zeros, lanes=len(rows)
    )
    if got != src + [x ^ y for x, y in zip(mask, target)] + zeros:
        raise AssertionError((variant, w))
    print(variant, w, len(rows), size, flush=True)


if __name__ == "__main__":
    for w in range(2, 6):
        pairs = v1.forms(w)
        answers = [rp.expected(row)[2] for row in pairs]
        for variant in ("r_plus", "r", "v1", "v1_shared"):
            check(w, variant, pairs, answers)
        triples = [
            (a, b, c)
            for a in range(1, 1 << w)
            for c in range(1, 1 << w)
            for b in range(-isqrt(4 * a * c - 1), isqrt(4 * a * c - 1) + 1)
        ]
        check(w, "reduction", triples, [e2.reference(*t) for t in triples])

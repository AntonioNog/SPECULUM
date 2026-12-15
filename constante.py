"""Partial evaluation. Fixed g must be loaded in the second register."""

from acumulador import classes
from simulador import validate, audit
from speculum_rapido import Speculum
from ancho import recursos


def specialized(model, g):
    w = model.w
    validate(g + g, w)
    m = 3 * w + 1
    state = [None] * m
    for x, k in zip(g, (w, w + 1, w)):
        state.extend((x >> i) & 1 for i in range(k))
    state.extend([None] * (6 * w + 15))
    state.extend([0] * (model.plan()[0] - len(state)))
    for gate in model.gates():
        target = gate[-1]
        controls = gate[:-1]
        if any(state[i] == 0 for i in controls):
            continue
        active = tuple(i for i in controls if state[i] is None)
        if active:
            state[target] = None
        elif state[target] is not None:
            state[target] ^= 1
        yield active + (target,)


if __name__ == "__main__":
    for D, g in [(23, (2, 1, 3)), (47, (3, 1, 4)), (119, (5, 1, 6))]:
        w = D.bit_length()
        model = Speculum(w, shared=True)
        rows = [x + g for x in classes(D)]
        stats = audit(model, rows, specialized(model, g))
        print(D, g, recursos(model)["CCX"], stats, flush=True)

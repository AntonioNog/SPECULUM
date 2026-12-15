"""Pruebas del puente con HarmoniQ.

Se saltan solas si HarmoniQ no está instalado, para que el repositorio siga
verde sin la dependencia. El flujo de integración continua sí la instala.
"""

import unittest

try:
    import grupos_de_clases as gc
    from harmoniq import QuantumCircuit

    HAY_HARMONIQ = True
except ImportError:  # pragma: no cover
    HAY_HARMONIQ = False


def bits(values, sizes):
    return [v >> j & 1 for v, n in zip(values, sizes) for j in range(n)]


@unittest.skipUnless(HAY_HARMONIQ, "instala HarmoniQ: pip install harmoniq")
class PuenteHarmoniQ(unittest.TestCase):
    def test_limpio(self):
        for variant in ("v1", "r_plus", "reduction"):
            with self.subTest(variant=variant):
                w = 3
                if variant == "reduction":
                    c = gc.gauss_reduction(w)
                    source = bits((3, 5, 4), [8] * 3)
                    dest = bits((2, 1, 3), [8] * 3)
                else:
                    c = gc.class_group_multiply(w, variant)
                    source = bits((6, 1, 7) * 2, [3, 4, 3] * 2)
                    dest = bits((2, -1, 21), [11] * 3)
                mask = [i % 2 for i in range(len(dest))]
                tail = [0] * (c.qubit_count - len(source) - len(dest))
                self.assertEqual(
                    gc.ReversiblePermutationEngine().run(c, source + mask + tail),
                    source + [x ^ y for x, y in zip(dest, mask)] + tail,
                )
                self.assertEqual(
                    gc.resources(w, variant).ccx,
                    sum(len(g) == 3 for g in gc.tuples(c)),
                )

    def test_qasm(self):
        for version in (2, 3):
            with self.subTest(version=version):
                c = gc.class_group_multiply(2)
                text = gc.export_reversible(c, version)
                self.assertEqual(
                    list(gc.tuples(gc.import_reversible(text))), list(gc.tuples(c))
                )
                with self.assertRaises(ValueError):
                    gc.import_reversible(text + "h q[0];")

    def test_rechazo(self):
        with self.assertRaises(ValueError):
            gc.ReversiblePermutationEngine().run(QuantumCircuit(1).h(0), [0])
        with self.assertRaises(ValueError):
            gc.class_group_multiply(1024)
        with self.assertRaises(ValueError):
            gc.gauss_reduction(1)

    def test_simbolico(self):
        for w, W, N in [(1024, 177406, 989208026), (2048, 354160, 3941211780)]:
            with self.subTest(width=w):
                r = gc.resources(w)
                self.assertEqual((r.wires, r.ccx), (W, N))

    def test_el_circuito_es_de_harmoniq(self):
        """El puente entrega circuitos de la librería, no una copia local."""
        c = gc.class_group_multiply(2)
        self.assertIsInstance(c, QuantumCircuit)
        self.assertGreater(c.depth, 0)


if __name__ == "__main__":
    unittest.main()

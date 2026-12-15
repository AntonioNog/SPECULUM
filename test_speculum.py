import tempfile, unittest
from pathlib import Path
from nucomp_lineal import Nucomp, Speculum, fourth_root
from ancho import recursos
from exportar_qasm import write, parse, check
from simulador import audit, validate
from composicion_lineal import forms
from speculum_rapido import expected


class Test(unittest.TestCase):
    def test_orientation(self):
        row = (6, 1, 7) * 2
        self.assertEqual(expected(row)[2], (2, -1, 21))
        for limit in (1, 4, 6, 15):
            audit(Nucomp(4, limit=limit), [row, (6, 1, 7, 6, -1, 7)])

    def test_invalid(self):
        for row in ((2, 0, 2) * 2, (1, 0, 1, 1, 1, 1), (3, -3, 4) * 2):
            with self.assertRaises(ValueError):
                validate(row, 3)
        self.assertEqual(fourth_root(80), 2)
        self.assertEqual(fourth_root(81), 3)

    def test_qasm(self):
        for model in (Nucomp(2, limit=1), Speculum(2, shared=True)):
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "test.qasm.gz"
                write(model, path)
                n = check(model, path)
                r = recursos(model)
                self.assertEqual(n, sum(r[k] for k in ("X", "CX", "CCX")))
                run = audit(model, forms(2), parse(path, r["W"]))
                for key in ("X", "CX", "CCX", "W"):
                    self.assertEqual(run[key], r[key])
                result = model.audit()
                self.assertEqual(run["D"], result["D"])
                clock = [0] * r["W"]
                for gate in model.gates():
                    t = max(clock[i] for i in gate) + (len(gate) == 3)
                    for i in gate:
                        clock[i] = t
                self.assertEqual(max(clock), result["Dccx"])

    def test_width(self):
        for w in (2, 3, 4, 7, 8, 15, 16, 31, 32, 64):
            for m in (Speculum(w, shared=True), Nucomp(w)):
                self.assertGreater(recursos(m)["scratch"], 0)


if __name__ == "__main__":
    unittest.main()

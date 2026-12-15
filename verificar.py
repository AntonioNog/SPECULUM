"""Compare deterministic logs. Use --full for the 403-descent circuit."""

import sys, subprocess
from pathlib import Path

root = Path(__file__).resolve().parent


def reproduce(name, script, *args):
    data = subprocess.check_output([sys.executable, script, *args], cwd=root, text=True)
    ref = (root / "resultados" / name).read_text()
    if data != ref:
        raise AssertionError("mismatch: " + name)
    print("OK", name, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    subprocess.run([sys.executable, "-m", "unittest", "-v"], cwd=root, check=True)
    reproduce("ancho.jsonl", "ancho.py", "2", "4", "5", "16", "32", "64", "1024")
    reproduce("v1.txt", "composicion_lineal.py")
    reproduce("exhaustiva.txt", "exhaustiva.py")
    reproduce("acumulador.txt", "acumulador.py")
    reproduce("constante.txt", "constante.py")
    from clifford_t import check

    print("CCX matrix max error", check())
    if "--full" in sys.argv:
        reproduce("bateria.txt", "bateria.py")
        reproduce("testigo.txt", "testigo.py")
        reproduce("hist.txt", "historico/verificar.py")

from nucomp_lineal import Nucomp, Speculum
from composicion_lineal import forms
from simulador import audit

if __name__ == "__main__":
    for w in range(2, 6):
        rows = forms(w)
        for m in (Speculum(w, shared=True), Nucomp(w), Nucomp(w, limit=1)):
            print(m, audit(m, rows), flush=True)

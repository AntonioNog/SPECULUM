"""Exporta un producto limpio al formato nativo HQC de HarmoniQ.

La rejilla del compositor (@columna,fila) la asigna la propia librería, así que
este exportador construye el circuito con HarmoniQ y deja que ella serialice.
No reimplementa el formato: así no puede divergir de la especificación.

Para anchos grandes no hay archivo que escribir, hay fórmulas: usar ancho.py o
contraste_formulas.py, que cuentan sin expandir la lista de puertas.

    python3 exportar_hqc.py 3 producto.hqc
    python3 exportar_hqc.py 2 r.hqc --variante r

Requiere HarmoniQ:  pip install harmoniq
"""

import argparse
from pathlib import Path

import grupos_de_clases as gc

LIMITE = 5

VARIANTES = ("v1", "v1_shared", "r", "r_plus", "reduction")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ancho", type=int, help=f"ancho de registro, de 2 a {LIMITE}")
    p.add_argument("destino", type=Path, help="archivo .hqc a escribir; no debe existir")
    p.add_argument("--variante", default="r_plus", choices=VARIANTES)
    a = p.parse_args()

    if not 2 <= a.ancho <= LIMITE:
        raise SystemExit(
            f"ancho entre 2 y {LIMITE}. Por encima, contar con "
            "ancho.py o contraste_formulas.py en vez de escribir el archivo."
        )

    from harmoniq import from_hqc, to_hqc

    if a.variante == "reduction":
        circuito = gc.gauss_reduction(a.ancho)
    else:
        circuito = gc.class_group_multiply(a.ancho, variant=a.variante)

    texto = to_hqc(circuito)
    # Releer antes de escribir: el archivo que se entrega ya volvió una vez.
    vuelta = from_hqc(texto).circuit
    if vuelta.qubit_count != circuito.qubit_count or to_hqc(vuelta) != texto:
        raise SystemExit("la ida y vuelta por HQC no coincide")

    with open(a.destino, "x", encoding="utf-8") as f:
        f.write(texto)
    print(a.variante, a.ancho, circuito.qubit_count, len(texto.splitlines()), a.destino)


if __name__ == "__main__":
    main()

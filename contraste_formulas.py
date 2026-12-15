"""Contraste independiente de las fórmulas de los cuadros 7.6a, 7.6b y 7.6c.

Reprograma desde el texto las fórmulas de ancho de v1 compartida y de R, y
recompone el coste CCX de las tres redes por bloque. No usa el generador de R+
salvo para leer su desglose ya medido.

  ancho de v1 compartida   327 w + 51 l + 514        (teorema 4)
  ancho de R               297 w + 38 l + 417        (prueba del teorema 4)
  ancho de R+              speculum_rapido.costs(w, shared=True)
  l = floor(log2 w) + 1

R comparte con R+ el camino aritmético (productos, divisiones, sumas y
selección) y conserva de v1 los dos certificados de Bézout y el reductor. Los
bloques de v1 son los de composicion_lineal.costs, separados.

Las capas lógicas de v1 y R proceden de la simulación por lotes de 7.6.1 y no
de estas fórmulas: este contraste cubre hilos y CCX.

Uso:  python3 contraste_formulas.py
"""

import composicion_lineal as v1
import speculum_rapido as rp

PUBLICADO_76A = {  # cuadro 7.6a, R+ con banco compartido
    2: (770, 19_016), 3: (933, 27_584), 4: (1_146, 42_346), 5: (1_309, 54_594),
}

PUBLICADO_76B = {  # cuadro 7.6b, w = 1024
    "v1 compartida": (335_923, 6_735_404_354),
    "R": (304_963, 6_177_769_886),
    "R+": (177_406, 989_208_026),
}

PUBLICADO_76C = {  # cuadro 7.6c, w = 1024
    "v1 compartida": {"aritmetica": 646_573_378, "bezout": 1_085_136_896, "reductor": 5_003_694_080},
    "R": {"aritmetica": 88_938_910, "bezout": 1_085_136_896, "reductor": 5_003_694_080},
    "R+": {"aritmetica": 88_938_910, "bezout": 293_036_032, "reductor": 607_233_084},
}

PUBLICADO_2048 = (354_160, 3_941_211_780)  # R+ a w = 2048


def bloques_v1(w):
    u = w + w.bit_length() + 4
    bezout = 2 * (4 * w * (126 * u + 14) + 2 * w * (3 * w - 2))
    reductor = 28 * w * (170 * w + 435)
    return {"aritmetica": v1.costs(w)[1] - bezout - reductor,
            "bezout": bezout, "reductor": reductor}


def bloques_rp(w):
    b = rp.breakdown(w)
    return {"aritmetica": b["mul"] + b["div"] + b["add"],
            "bezout": b["bezout"], "reductor": b["reducer"]}


def bloques_r(w):
    uno, mas = bloques_v1(w), bloques_rp(w)
    return {"aritmetica": mas["aritmetica"],
            "bezout": uno["bezout"], "reductor": uno["reductor"]}


def ancho_v1(w):
    return 327 * w + 51 * w.bit_length() + 514


def ancho_r(w):
    return 297 * w + 38 * w.bit_length() + 417


def redes(w):
    return {"v1 compartida": (ancho_v1(w), bloques_v1(w)),
            "R": (ancho_r(w), bloques_r(w)),
            "R+": (rp.costs(w, True)[0], bloques_rp(w))}


def main():
    fallos = []

    print("Cuadro 7.6a — R+ con banco compartido")
    for w, esperado in PUBLICADO_76A.items():
        obtenido = tuple(rp.costs(w, True))
        bien = obtenido == esperado
        fallos += [] if bien else [f"7.6a w={w}: {obtenido} != {esperado}"]
        print(f"  w={w:<5}{obtenido[0]:>10,}{obtenido[1]:>14,}   {'ok' if bien else 'DIFIERE'}")

    w = 1024
    filas = redes(w)
    print(f"\nCuadro 7.6b — w = {w}, l = {w.bit_length()}")
    print(f"  {'Red':<15}{'Hilos':>12}{'CCX':>18}")
    for nombre, (ancho, bloques) in filas.items():
        obtenido = (ancho, sum(bloques.values()))
        bien = obtenido == PUBLICADO_76B[nombre]
        fallos += [] if bien else [f"7.6b {nombre}: {obtenido} != {PUBLICADO_76B[nombre]}"]
        print(f"  {nombre:<15}{ancho:>12,}{obtenido[1]:>18,}   {'ok' if bien else 'DIFIERE'}")

    print(f"\nCuadro 7.6c — w = {w}")
    etiquetas = {"aritmetica": "Aritmética", "bezout": "Dos Bézout", "reductor": "Reducción"}
    print(f"  {'Bloque':<13}" + "".join(f"{n:>18}" for n in filas))
    for k, etiqueta in etiquetas.items():
        print(f"  {etiqueta:<13}" + "".join(f"{filas[n][1][k]:>18,}" for n in filas))
    for nombre, (_, bloques) in filas.items():
        if bloques != PUBLICADO_76C[nombre]:
            fallos.append(f"7.6c {nombre}: {bloques} != {PUBLICADO_76C[nombre]}")

    obtenido = tuple(rp.costs(2048, True))
    bien = obtenido == PUBLICADO_2048
    fallos += [] if bien else [f"2048: {obtenido} != {PUBLICADO_2048}"]
    print(f"\nR+ a w = 2048: {obtenido[0]:,} hilos, {obtenido[1]:,} CCX   {'ok' if bien else 'DIFIERE'}")

    print()
    for f in fallos:
        print("  FALLO:", f)
    print(f"fallos: {len(fallos)}")
    return 1 if fallos else 0


if __name__ == "__main__":
    raise SystemExit(main())

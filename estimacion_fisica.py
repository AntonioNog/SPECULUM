"""Traduce el recuento lógico de una corrida a recursos físicos.

Reproduce el cuadro B.8 a partir de los supuestos de la sección de estimación
física y escribe resultados/estimacion_fisica.csv con la distancia de código,
las fábricas, los cúbits físicos, los días y el volumen.

Supuestos, todos declarados en el artículo:
  error físico p = 1e-3; ciclo del código de superficie 1 us
  error lógico por cúbit y ciclo  0,1 (100 p)^((d+1)/2)
  d = mínima impar con error de memoria acumulado < 1e-2
  cúbits físicos por lógico  2 (d+1)^2, con factor 1,5 de ruteo
  fábrica de estados CCZ: 6 d ciclos por estado, 150 d^2 cúbits físicos
  calendario serial: un Toffoli por tiempo de reacción t_r

Uso:  python3 estimacion_fisica.py > resultados/estimacion_fisica.csv
"""

import csv
import sys
from math import ceil

P_FISICO = 1e-3
CICLO_US = 1.0
ERROR_OBJETIVO = 1e-2
VENTANA_CHIA_S = 600.0


def error_por_cubit_y_ciclo(d: int) -> float:
    return 0.1 * (100 * P_FISICO) ** ((d + 1) / 2)


def distancia(logicos: int, ciclos: float) -> int:
    """La mínima impar que deja el error de memoria acumulado bajo el objetivo."""
    d = 3
    while logicos * ciclos * error_por_cubit_y_ciclo(d) >= ERROR_OBJETIVO:
        d += 2
        if d > 999:
            raise ValueError("no converge")
    return d


def fila(nombre: str, toffoli: float, logicos: int, t_r_us: float) -> dict:
    ciclos = toffoli * t_r_us / CICLO_US
    d = distancia(logicos, ciclos)
    fisicos_datos = logicos * 2 * (d + 1) ** 2 * 1.5
    # En serie se consume un estado CCZ cada t_r; cada fábrica tarda 6 d ciclos.
    fabricas = ceil(6 * d * CICLO_US / t_r_us)
    fisicos_fabricas = fabricas * 150 * d * d
    fisicos = fisicos_datos + fisicos_fabricas
    segundos = toffoli * t_r_us * 1e-6
    dias = segundos / 86400
    return {
        "diseno": nombre,
        "t_r_us": t_r_us,
        "toffoli": f"{toffoli:.4g}",
        "logicos": logicos,
        "d": d,
        "fabricas": fabricas,
        "fisicos_datos": f"{fisicos_datos:.4g}",
        "fisicos_fabricas": f"{fisicos_fabricas:.4g}",
        "fisicos": f"{fisicos:.3g}",
        "peso_fabricas_pct": f"{100 * fisicos_fabricas / fisicos:.1f}",
        "dias": f"{dias:.3g}",
        "veces_ventana": f"{segundos / VENTANA_CHIA_S:.0f}",
        "volumen_cubit_dia": f"{fisicos * dias:.3g}",
    }


DISENOS = [
    ("R+", 3.442e11, 177_414),
    ("NUCOMP equilibrado (modelo)", 3.56e10, 83_050),
    ("NUCOMP peor caso (modelo)", 6.11e10, 83_050),
]

if __name__ == "__main__":
    filas = [fila(n, t, w, tr) for n, t, w in DISENOS for tr in (1.0, 10.0)]
    salida = csv.DictWriter(sys.stdout, fieldnames=list(filas[0]))
    salida.writeheader()
    salida.writerows(filas)

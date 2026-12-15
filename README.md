# SPECULUM · Circuitos reversibles para Cl(Δ)

Este repositorio implementa la composición y reducción de formas cuadráticas binarias positivas primitivas de igual discriminante negativo. Ofrece tres generadores de puertas X, CX y CCX, simulación exacta en la base computacional, exportación OpenQASM 3 y conteos lógicos. Es un artefacto de investigación. La variante NUCOMP de este repositorio tiene un coste mayor que R+.

## Reproducción

Se probó localmente con CPython 3.12.2 y cc en macOS. Usar Python 3.12 sin -O y un compilador C accesible como cc en un sistema tipo Unix. El núcleo usa la biblioteca estándar. El intérprete acelerado compila una biblioteca temporal en el equipo local. Las interfaces opcionales de Qualtran y Qiskit quedan fuera de la prueba predeterminada.

```sh
python3 -m unittest -v
python3 ancho.py 5 16 32 64 1024
python3 verificar.py
python3 verificar.py --full
```

El último comando incluye la batería intermedia, el testigo grande y las once pruebas históricas. Puede tardar varios minutos. Los registros de referencia están en resultados/. W incluye entradas, destino y auxiliares. D es la profundidad con una unidad por puerta y exclusión por hilo. Dccx asigna peso uno sólo a CCX y propaga dependencias por X y CX. Estos calendarios conservan el orden por hilo y presuponen conectividad libre.

## Uso mínimo

```python
from speculum_rapido import Speculum, expected
from nucomp_lineal import Nucomp, fourth_root
from simulador import audit

row = (6, 1, 7, 6, 1, 7)
print(expected(row)[2])  # (2, -1, 21)
for model in [Speculum(4, shared=True), Nucomp(4, limit=fourth_root(167))]:
    print(audit(model, [row]))
    print(next(model.gates()))  # controles primero y destino al final
```

La salida que imprime expected es la referencia por ideales. audit aplica las puertas y exige coincidencia, preservación de las entradas y limpieza de cada auxiliar. El método interno model.audit procesa de 1 a 64 carriles y presupone entradas admisibles. El envoltorio simulador.audit valida el dominio y usa enteros de Python para admitir lotes mayores.

### Contrato de los registros

Las entradas (a,b,c) y (e,f,g) tienen anchos (w,w+1,w) cada una. Sólo el término medio lleva signo. Se exige w ≥ 2, 0 < a ≤ c < 2^w, −a < b ≤ a, b ≥ 0 en empate, contenido uno y el mismo discriminante en las dos formas. Se admiten factores comunes entre los líderes. El destino tiene tres palabras de 2w+5 bits, con complemento a dos para valores negativos. Cada palabra se ordena desde el bit bajo. La operación preserva las entradas y aplica XOR del producto canónico a un destino arbitrario. Fuera de la promesa sólo se garantiza la permutación que definen las puertas.

Para actualizar el primer operando en el sitio, usar acumulador.gates(model) y cargar sólo las dos entradas. El resto comienza en cero. Se requiere una codificación cerrada, por ejemplo w ≥ bit_length(|Δ|). Esta interfaz y la XOR difieren en sus costes. No conectar en cascada dos productos XOR truncando el resultado sin comprobar el rango.

### Exportar

```sh
python3 exportar_qasm.py 3 rplus.qasm.gz
python3 exportar_qasm.py 3 nucomp.qasm.gz --nucomp --limit 2
```

Usar una ruta nueva. El sufijo .gz activa compresión. El exportador del oráculo XOR relee y coteja cada puerta y operando con su propio lector de este subconjunto. No prepara las entradas ni inserta medidas. Evitar tamaños grandes, que producen miles de millones de líneas. La validación de sintaxis con un compilador de terceros queda pendiente.

## Mapa del repositorio

| Archivo | Función |
|---|---|
| composicion_lineal.py | Versión v1 autónoma del cuadro 8 y simulador de base |
| speculum_rapido.py | R+, Bézout, multiplicación, división, reductor y motor C |
| nucomp_lineal.py | Euclides parcial reversible y reconstrucción por forma cuadrática |
| simulador.py | Planos de bits, controles de dominio y verificación de todos los hilos |
| ancho.py | Inventario analítico contrastado con las plantillas |
| acumulador.py | Traslación en el sitio y enumeración de clases |
| constante.py | Propagación conservadora de constantes para un segundo operando fijo |
| clifford_t.py | Descomposición unitaria de referencia con siete T o T inversas por CCX |
| exhaustiva.py, bateria.py, testigo.py | Ensayos pequeños, intermedios y de 403 descensos |
| historico/ | Suite anterior del artículo, con su propio controlador |
| NOTAS.md | Invariantes, resultados y correcciones para el manuscrito |

## Resultados del oráculo XOR

| w | Pares por red | W R+ | CCX R+ | W NUCOMP | CCX NUCOMP |
|---:|---:|---:|---:|---:|---:|
|5|69 841|1 309|54 594|3 072|256 422|
|16|4 096|3 274|343 280|7 207|1 306 874|
|32|4 096|6 052|1 160 736|13 149|4 256 070|
|64|4 096|11 606|4 256 762|24 995|15 200 730|
|1024|1|177 406|989 208 026|379 387|3 467 961 722|

Los recuentos son por producto limpio, no por lote. Las pruebas exhaustivas abarcan w de 2 a 5. Los otros lotes son finitos. El testigo de 403 descensos se refiere al producto centrado de Gauss y no al número de iteraciones ejecutadas por NUCOMP. No se midieron cúbits físicos ni tiempos de factorización.

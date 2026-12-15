# SPECULUM · Aritmética reversible de grupos de clases

[![Pruebas](https://github.com/AntonioNog/SPECULUM/actions/workflows/tests.yml/badge.svg)](https://github.com/AntonioNog/SPECULUM/actions/workflows/tests.yml)
[Versión citada en el artículo](https://github.com/AntonioNog/SPECULUM/tree/85783704d301adfdc649094c8d5900a80aa7e1cd) · [Auditoría matemática](NOTAS.md) · [HarmoniQ para Python](https://github.com/AntonioNog/HarmoniQ-Python)

**José Antonio Noguerón Méndez** · Circuitos X, CX y CCX para la ley de grupo en Cl(Δ), con Δ negativo.

SPECULUM genera la composición de Gauss seguida de reducción canónica, admite divisores comunes entre los líderes y comprueba la limpieza de auxiliares. Cada ejemplo tiene una referencia aritmética y una unidad de coste explícita.

## Elegir una ruta de verificación

| Objetivo | Comando desde la raíz | Evidencia |
|---|---|---|
| Comprobar la instalación | `python3 -m unittest -v` | Orientación, anchos, entradas inválidas y OpenQASM |
| Recontar sin expandir la lista de puertas | `python3 ancho.py 1024 2048` | Hilos y puertas por bloque |
| Reproducir el dominio pequeño | `python3 exhaustiva.py` | [Resultados de 2 a 5 bits](resultados/exhaustiva.txt) |
| Probar la traslación en el sitio | `python3 acumulador.py` | [Permutaciones por discriminante](resultados/acumulador.txt) |
| Ejecutar casos intermedios | `python3 bateria.py` | [4 096 pares por ancho](resultados/bateria.txt) |
| Reproducir los 403 descensos | `python3 testigo.py` | [Producto normalizado](resultados/testigo.txt) |
| Reproducir el cuadro 7.6b entero | `python3 profundos.py`, `python3 adversarios.py` | [Segundo lote](resultados/profundos.txt) · [Primer lote](resultados/adversarios.txt) |
| Contrastar las fórmulas de los tres cuadros | `python3 contraste_formulas.py` | Ancho y CCX de v1, R y R+ sin simular |
| Auditar la red R a 1024 bits | `python3 validar_1024.py` | [Los dos lotes, 124 pares](resultados/validar_1024.txt) |
| Auditar R+ a 2048 bits | `python3 validar_2048.py` | [Ocho pares adicionales](resultados/validar_2048.txt) |
| Prototipo de ventanas de Lehmer | `python3 lehmer_comprimido.py` | [10 000 pares](resultados/lehmer_comprimido.txt) |
| Comprobar las cotas finitas | `python3 verify_bounds.py` | [1 600 matrices de Gram](resultados/bounds.txt) |

Algunos controladores importan módulos de `historico/`. Al ejecutarlos sueltos, añadir esa carpeta a la ruta: `PYTHONPATH=historico python3 control.py`. `verificar.py` ya lo hace.

## Interoperabilidad con HarmoniQ

SPECULUM usa [HarmoniQ-Python](https://github.com/AntonioNog/HarmoniQ-Python) como librería: el módulo [`grupos_de_clases.py`](grupos_de_clases.py) toma los generadores de reducción, v1 y R+ de este repositorio y los entrega como circuitos de HarmoniQ. La dependencia va en un solo sentido; la librería no contiene nada de SPECULUM.

```sh
pip install git+https://github.com/AntonioNog/HarmoniQ-Python.git
```

```python
import grupos_de_clases as gc

c = gc.class_group_multiply(width=2, variant="r_plus")
assert c.qubit_count == gc.resources(2).wires == 770
print(gc.resources(1024))    # Resources(wires=177406, ccx=989208026)
```

Las cinco variantes son `reduction`, `v1`, `v1_shared`, `r` y `r_plus`. `v1`
usa el calendario de bancos separados de 6.1; `v1_shared` es la misma red con
el banco común del teorema 4, de modo que su coste CCX es el mismo y sólo
cambian el ancho y la profundidad. `r` es el control intermedio: la aritmética
de R+ con el Bézout y el reductor de v1. Las tres últimas dan a 1024 bits
exactamente las tres filas del cuadro 7.6b del artículo.

```python
for variante in ("v1_shared", "r", "r_plus"):
    print(variante, gc.resources(1024, variante))
# v1_shared Resources(wires=335923, ccx=6735404354)
# r         Resources(wires=304963, ccx=6177769886)
# r_plus    Resources(wires=177406, ccx=989208026)
```

El circuito es un `QuantumCircuit` de HarmoniQ, así que se guarda sin pérdida en su formato nativo HQC:

```python
from harmoniq import to_hqc, from_hqc

texto = to_hqc(c)
assert from_hqc(texto).circuit.qubit_count == 770
```

También lee el subconjunto reversible de OpenQASM que emite este repositorio. Ejecuta desde SPECULUM en una ruta donde no exista `producto.qasm`.

```sh
python3 exportar_qasm.py 2 producto.qasm
```

```python
from pathlib import Path
import grupos_de_clases as gc
c = gc.import_reversible(Path("producto.qasm").read_text())
assert c.qubit_count == gc.resources(2).wires == 770
```

Para la auditoría exhaustiva de los generadores contra HarmoniQ: `python3 auditoria_harmoniq.py`.

El motor de permutaciones opera sobre estados de base. Evita ejecutar estas redes en un simulador que reserve amplitudes para todos los estados. En anchos grandes usa fórmulas o recorridos en flujo.

## Licencia

El código está bajo [Apache 2.0](LICENSE). La documentación, los registros de
`resultados/` y de `historico/`, los archivos de auditoría en JSON y el texto del
artículo están bajo [CC BY 4.0](LICENSE-DOCS.md). Al reutilizar cualquier parte,
cita el commit verificado: `SHA256.txt` fija el contenido exacto de esa versión.

## Qué reproduce la integración continua

El flujo de [GitHub Actions](.github/workflows/tests.yml) tiene dos trabajos. El primero ejecuta las pruebas unitarias y compara con su registro las salidas de acumulador, exhaustiva, los contrastes de R y R+ en anchos chicos, el prototipo de Lehmer y las cotas finitas; además corre `contraste_formulas.py`, que falla si alguna fórmula deja de reproducir los cuadros 7.6a, 7.6b o 7.6c. El segundo audita los dos lotes de 64 pares a 1024 bits y tarda unos minutos. La batería intermedia y el testigo de 403 descensos se ejecutan aparte. Las estimaciones de tiempo físico dependen del modelo de hardware.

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
| speculum_qualtran.py | v1 por plantillas en flujo, con intérprete C y recursos de Qualtran |
| aritmetica_compacta.py | Control intermedio R: aritmética de R+ sobre el Bézout y el reductor de v1 |
| lehmer_comprimido.py | Prototipo de ventanas de Lehmer de la sección 6.4 |
| adversarios.py, profundos.py | Los dos lotes de 64 pares a 1024 bits y su reloj entero |
| validar_*.py, rapido_*.py | Auditorías de R y de R+ a anchos chicos, 1024 y 2048 bits |
| intermedios.py, control.py, contraste.py | Contrastes independientes contra la referencia entera |
| contraste_formulas.py | Reprograma desde el texto las fórmulas de los cuadros 7.6a, 7.6b y 7.6c |
| verify_bounds.py, estimacion_fisica.py | Cotas finitas de la proposición 1.2 y cuadro B.8 |
| exhaustiva.py, bateria.py, testigo.py | Ensayos pequeños, intermedios y de 403 descensos |
| *.json en la raíz | Registros de auditoría que los controladores leen por nombre |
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

# Auditoría de la ley de grupo y cambios que requiere el preprint

## Sección 6.7 y cuadro 6.7b

**Construcción matemática.** La variante implementada usa el orden de operandos del prefijo de R+. Es una variante de NUCOMP por Euclides parcial y evaluación de una forma. No reproduce los once productos y diez divisiones presupuestados en 6.7. Tampoco supone líderes equilibrados. El corte L ≥ 1 es público. Para un discriminante fijo puede elegirse la raíz cuarta entera de su magnitud. Para lotes mixtos se usa por defecto 2^⌊w/2⌋. No se escoge el reloj en función de la rama.

Sean d = mcd(a,e,(b+f)/2), p = a/d, q = e/d y k el residuo de T del prefijo de R+ módulo q. La identidad de composición de 6.1 da, antes de centrar, la forma de líder pq y término medio b+2pk. Defínase

    Q(r,t) = p r² − b r t + cd t².

Sobre las columnas (q,0) y (k,−1), la forma Q/q tiene líder pq, término medio b+2pk y discriminante Δ. En efecto, el determinante de la matriz es −q y el discriminante de Q es b²−4pcd = Δ. El tercer coeficiente está determinado por estos datos. La integralidad utiliza la identidad de composición del prefijo.

**Invariante de Euclides.** Al abrir una división las filas son (x,X),(y,Y), inicialmente (q,0),(k,−1). Mientras y>L se reemplazan por (y,Y),(x−hy,X−hY) con h=⌊x/y⌋. Los dos componentes sufren la misma operación. El determinante alterna entre −q y q. El par de vectores genera el mismo retículo. Las columnas de salida se toman en orden inverso, primero (y,Y) y luego (x,X). El signo aplicado al segundo vector es (−1)^(s+1) después de s divisiones, de modo que el cambio respecto de la base inicial tiene determinante +1. Basta cambiar el signo del término medio. Omitir el intercambio de orientación devuelve la clase inversa en el cuadrado de (6,1,7), que debe dar (2,−1,21).

El circuito calcula las dos normas divididas por q y la norma de la suma dividida por q. La tercera menos las dos primeras es la polarización. Las tres divisiones son exactas porque cada vector es combinación entera de la base original. Así se evita dividir por un cofactor que podría anularse. Si k=0 o y≤L se conserva la base inicial hasta la corrección de orientación.

**Reloj y cotas.** Al comienzo de cada división, S=y, J=Y y pos=1. En subida y bajada, S=2^i y, J=2^i Y, pos=2^i. En la subida se dobla mientras 2S≤x. La bajada resta (S,J) cuando x≥S y deshace un desplazamiento por nivel. Antes de probar cada bit, 0≤x<2S. Tras probarlo, x<S. Al alcanzar i=0 se intercambian las filas y se reponen las copias. Al terminar se congelan las filas. Los cinco predicados se guardan antes de tocar las palabras. El camino inverso usa esos mismos controles tras copiar la salida.

Para un cociente h se gastan 2⌊log₂ h⌋+2 rondas. El producto de los cocientes no supera q por telescopado de los restos positivos. Cada dos divisiones el mayor resto se reduce al menos a la mitad, pues el segundo resto es menor que la mitad del primero o la primera resta lo deja por debajo de esa mitad. Por tanto s≤2w y bastan 6w+2 rondas. Esta justificación no presupone que una ranura complete una división arbitraria.

Los cofactores alternan de signo con x|Y|+y|X|=q en las fronteras de división. De ahí 2^i|Y|≤q cuando 2^i y≤x inicial. Las restas parciales permanecen dentro de la magnitud del cofactor final, ≤q. Las sumas de dos filas caben en w+3 bits con signo. Para sus componentes |r|,|t|≤2q se tiene Q(r,t)/q ≤ 4q(p+|b|+cd) < 12·2^(2w), usando qcd=ec. Por ello N=2w+6 bits bastan para normas y polarización. El reductor general dispone de 7N rondas y N+5 bits por palabra. El resultado reducido cabe en el puerto de 2w+5 bits porque a'≤√(|Δ|/3) y c'≤(|Δ|+a'²)/(4a'). La copia sólo toma los bits bajos de ese puerto.

## Coste de la implementación

**Contabilidad de plantillas.** Con ℓ=bit_length(w), el ancho reservado de NUCOMP es 369w+38ℓ+1113. Se obtiene sumando los puertos y bancos del prefijo de R+, la división de T sesgada por un múltiplo de q, seis palabras de n=w+3 bits, w+1 bits de posición, dos indicadores, 5(6w+2) bits de historia y 12n+16 temporales. Se añaden el producto cd, tres evaluaciones de norma, dos sumas y una copia de signo, y el reductor de 28(N+5)+18+56N hilos con sus puertos. Los anchos de los productos son la suma de los dos anchos más uno y cada división reserva el ancho del resto y el del cociente. El generador no comparte los bancos de esta variante.

El coeficiente cuadrático de CCX es 3280. El detalle es 276 para Bézout, 312 para Euclides parcial, 128 para productos, 44 para divisiones y 2520 para la reducción. Los sumadores externos son de orden inferior. El coste de Euclides es 2(6w+2)(26w+80). Por ronda hay 6n CCX en comparadores con su inversa, diez en las conjunciones de los predicados, 4n+2w−2 en escalas, 8n en restas y 6n en copias e intercambios. ancho.py contrasta las fórmulas de cada bloque con el flujo de plantillas. La longitud del circuito es cuadrática y el ancho lineal. No confundir ancho lógico con la memoria que usaría almacenar toda la lista de puertas.

**Verificación finita.** Los informes de resultados/ incluyen la descomputación. A w=1024 el reductor de esta variante consume 2 664 732 252 de las 3 467 961 722 CCX. Es el primer bloque que conviene sustituir para acercarse a la previsión del artículo. La comparación es entre generadores con la misma interfaz XOR, con banco común en R+ y bancos privados en NUCOMP. El factor estimado de seis a diez del resumen sigue sin demostrarse.

## Contratos y pruebas

- La referencia independiente forma cuatro generadores del ideal producto, extrae el índice mediante menores y reconstruye el término medio por Bézout. Comparar sólo el discriminante es insuficiente. La referencia y el circuito usan la misma convención de bordes.
- La simulación entera compara todos los hilos con la entrada y el XOR esperado, con un patrón inicial alternado en el destino. El destino sólo es blanco de CX de copia. Por linealidad de la XOR, el contrato se extiende a destinos arbitrarios para cada entrada validada. No se simularon amplitudes de una máquina física.
- Para el acumulador se calcula xg, se intercambia con x y se aplica el segundo producto por g inverso para cancelar x. La conjugación conserva el representante en a=b o a=c y revierte b en el interior. Con D=|Δ|<2^w se tiene c≤D/3 y el grupo cabe en los puertos. Se comprobó además que cada traslación permuta la lista completa. No sumar los 40 pares de w=5 a los 815 de w=7 como si fueran distintos.
- Las baterías de 16, 32 y 64 bits usan semilla 57123+w. Contienen 685, 717 y 694 pares con d>1 respectivamente. Los controles incluyen acarreos, líderes vecinos, cuadrados, inversas y s=0. El testigo grande se reconstruye aritméticamente y audita por separado.
- Una verificación formal del generador exigiría probar por inducción el certificado de cada ronda de Bézout, el rango y signo del resto no restaurador, la suma parcial de dígitos del producto, la ausencia de alias al reasignar bancos, las relaciones de escala del reductor y la inversión exacta de las plantillas. Las pruebas anteriores tratan el algoritmo y los recuentos. No certifican automáticamente el código para todo w.

## Qué cambiar en el artículo

1. **Resumen, 6.7 y problema 1.** Incluir la variante de referencia emitida y sus medidas aparte del cuadro 6.7b. Mantener abierta la versión de medio tamaño. Esta implementación usa un reductor de ancho conservador y tres normas.
2. **7.6 y problema 2.** Añadir las baterías y los dos contratos. La corrección universal de la compilación continúa abierta.
3. **B.6 y problema 3.** Para el testigo R+ la descomposición unitaria directa cuesta 6 924 456 182 T o T inversas. Es exactamente siete por CCX para esa traducción. La optimización por medición requiere demostrar qué AND temporales pueden borrarse sin fases residuales.
4. **Problema 4.** Las pruebas de la ley de grupo no incluyen muestreo de Fourier, probabilidad de recuperar el orden ni coste de repeticiones.
5. **B.8 y problema 5.** Sustituir el proxy serial sólo al nivel de producto. A w=1024, la profundidad ponderada CCX es 505 862 594 en R+ y 1 814 959 942 en NUCOMP. No se han contado rutas, corrección de errores, latencias de medida ni fábricas.
6. **Problema 6.** La propagación local de constantes para Δ igual a −23, −47 y −119 baja 54 594 a 54 272, 72 944 a 72 114 y 88 612 a 87 576 CCX respectivamente. El segundo registro debe iniciarse en el valor declarado. No se extrapola el ahorro.
7. **Problema 7.** La red medida sigue usando acarreo en cascada. Falta implementar y medir una versión de anticipación.
8. **Problema 8.** Ningún conteo del generador da una cota inferior para otros algoritmos.

En disponibilidad de código, distinguir el controlador de esta edición del histórico. El paquete reproduce las pruebas descritas en su README. No atribuirle la reproducción de todas las figuras ni de los 800 pares originales de 6.7.

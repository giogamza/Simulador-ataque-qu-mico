# Laboratorio virtual de figuras de corrosión

Simulador teórico del ataque químico sobre una cara {100} de NaCl. A partir de leyes físicas calcula cómo un golpe genera dislocaciones, cómo un reactivo las revela como figuras de corrosión y cuántas se alcanzan a contar en el microscopio. **No usa ni ajusta datos experimentales**: los resultados salen de las ecuaciones y de los parámetros elegidos.

Desarrollado para la Actividad 4 de Física Contemporánea II (Facultad de Ciencias, UNAM).

![Captura del simulador](captura.png)

## Archivos

| Archivo | Contenido |
| --- | --- |
| `index.html` | Interfaz: controles, campo del microscopio, gráficas, tabla del protocolo y cadena teórica. |
| `simulador.js` | Código fuente del modelo físico, del conteo y de las gráficas (las ecuaciones están resumidas en el comentario inicial). |
| `README.md` | Este archivo. |
| `captura.png` | Captura de pantalla del simulador. |

## Cómo ejecutarlo

1. Descarga el repositorio (botón **Code → Download ZIP**) o clónalo, y deja `index.html` y `simulador.js` en la misma carpeta.
2. Abre `index.html` con doble clic (Safari, Chrome, Firefox o Edge actualizados).
3. No hace falta instalar nada. Con internet carga la tipografía IBM Plex Sans; sin internet usa la letra del sistema y funciona igual.

Si el navegador bloquea archivos locales, abre una terminal en la carpeta y ejecuta:

```
python3 -m http.server 8000
```

y entra a `http://localhost:8000`.

## Cómo usarlo

- **Sumergir Δt**: aplica una inmersión del tiempo elegido (1–10 s) y toma la "foto". El ataque se detiene al terminar, como con el enjuague en piridina.
- **Ataque continuo / Pausar**: deja correr el tiempo de forma continua.
- **Reiniciar ataque**: vuelve a t = 0 con el mismo cristal. **Nuevo cristal**: sortea otra muestra con el mismo golpe.
- **Panel izquierdo**: parámetros del golpe (F, a_c, τ_CRSS, θ, x̄, ρ_fondo), del reactivo (σ, γ, βΩc_eq, J0, tiempo de inducción) y del microscopio (objetivo 4×, 10×, 40×).
- **Mapa del cristal**: toca un punto para mover el campo del microscopio respecto al golpe.
- **Casillas bajo el campo**: muestran todas las dislocaciones reales o el conteo (verde = figura aislada, naranja = figuras fusionadas que cuentan como una).
- **Repetir la práctica**: ejecuta solo el protocolo de la práctica (inmersiones de 5 s hasta 30 s, cambio de muestra, fotos a 35, 40 y 45 s) y llena una tabla y una gráfica.

---

## Lógica del programa

### Idea general

El programa sigue la misma cadena causal que el experimento real, y cada eslabón usa solo el resultado del anterior:

```
golpe → esfuerzo cortante → zona plástica → densidad de dislocaciones → posiciones de las dislocaciones
      → reactivo → velocidades de disolución → tamaño y profundidad de cada figura
      → microscopio → qué figuras se ven → cuáles se juntan → conteo N y densidad ρ̂
```

Hay dos tipos de cantidades:

- **Lo que hay en el cristal** (dónde están las dislocaciones y de qué tipo son). Se sortea una sola vez por cristal y no cambia durante el ataque.
- **Lo que produce el ataque** (ancho y profundidad de cada figura). Se acumula con cada inmersión.

El conteo se rehace después de cada paso, comparando las figuras con lo que el microscopio puede resolver. Por eso el número contado N puede subir y luego bajar aunque el número real de dislocaciones no cambie.

**Unidades internas:** posiciones y tamaños en µm, velocidades en µm/s, tiempos en s y densidades en cm⁻². Las constantes físicas están en SI.

**Constantes del NaCl** (inicio de `simulador.js`): parámetro de red a₀ = 5.64 Å; vector de Burgers b = a₀/√2; volumen molecular Ω = a₀³/4; altura de un escalón a = a₀/2; módulo de corte μ = 14 GPa; coeficiente de Poisson ν = 0.25; T = 295 K.

### Paso 1. El golpe y la zona plástica — `golpe()`, `tauAt()`

El golpe se trata como un contacto elástico de Hertz: una fuerza F repartida en un círculo de radio a_c. La presión máxima es

```
p0 = 3F / (2π a_c²)
```

y el esfuerzo cortante máximo bajo el contacto es aproximadamente τ0 = 0.31 p0. Dentro del contacto (r ≤ a_c) el programa toma τ = τ0, y fuera de él supone que el esfuerzo decae como

```
τ(r) = τ0 (a_c / r)²
```

Según la ley de Schmid, el cristal solo se deforma plásticamente donde el esfuerzo cortante supera el esfuerzo crítico τ_CRSS. Por eso la zona plástica termina en el radio donde τ(r) = τ_CRSS:

```
R_p = a_c √(τ0 / τ_CRSS)
```

Más allá de R_p el golpe no crea dislocaciones nuevas.

### Paso 2. Cuántas dislocaciones hay en cada punto — `rhoIso()`, `arms()`, `rhoAt()`

**Deformación → densidad.** Donde τ > τ_CRSS, el exceso de esfuerzo produce una deformación plástica γ_p = (τ − τ_CRSS)/θ, donde θ es el módulo de endurecimiento. El programa la limita a 0.01 para no salir del régimen de deformación pequeña. La relación de Orowan dice que esa deformación se debe a dislocaciones de vector b que recorren en promedio una distancia x̄, así que

```
ρ = γ_p / (b x̄)
```

**Forma de roseta.** En una cara {100} de NaCl el deslizamiento ocurre en planos {110}, por lo que las dislocaciones no se reparten en un círculo, sino en cuatro brazos. La función `arms()` mide la distancia del punto a cada una de las cuatro direcciones:

- los dos ejes, que corresponden a las direcciones ⟨100⟩;
- las dos diagonales, que corresponden a las direcciones ⟨110⟩.

A cada brazo le asigna un peso gaussiano de ancho w = 0.08 r + 20 µm (el brazo se ensancha al alejarse del golpe). La densidad se concentra en los brazos multiplicándola por un factor k (entre 1 y 30), que reparte en los brazos aproximadamente las mismas dislocaciones que habría en un anillo completo. Muy cerca del golpe (r < 3w) los brazos se confunden, así que ahí la densidad se deja igual en todas direcciones.

**Tipo de dislocación.** El brazo más cercano decide el tipo. En los brazos ⟨100⟩ las dislocaciones salen a la superficie como de **tornillo**, y en los ⟨110⟩ como de **borde**.

**Fondo.** El cristal ya tiene dislocaciones de crecimiento antes del golpe. Por eso la densidad total en un punto es

```
ρ(x, y) = ρ_fondo + ρ_golpe(r) · f_brazos(x, y)
```

### Paso 3. Dónde está cada dislocación — `generate()`

Las dislocaciones se colocan al azar, con más probabilidad donde ρ(x, y) es mayor. El programa lo hace así:

1. Revisa ρ en una rejilla de 41 × 41 puntos del campo y toma el máximo ρ_max (aumentado un 30 % por seguridad).
2. Calcula cuántas dislocaciones caben en promedio en el campo, λ = ρ_max · área, y sortea el número de candidatas alrededor de λ con una fluctuación de √λ, como en un proceso de Poisson.
3. **Método de rechazo:** a cada candidata le da una posición uniforme en el campo y la acepta con probabilidad ρ(x, y)/ρ_max. Así, las dislocaciones aceptadas siguen exactamente la distribución ρ(x, y).
4. A cada dislocación aceptada le asigna:
   - **un tipo:** si proviene del golpe, el tipo de su brazo; si es de fondo, tornillo o borde con probabilidad 1/2;
   - **un tiempo de inducción** al azar entre 0 y t_ind, porque el reactivo no empieza a abrir todas las figuras en el mismo instante.

El generador de números aleatorios tiene semilla fija y depende de la posición del campo y del objetivo. Así, si se repite el ataque sobre el mismo cristal se obtienen las mismas dislocaciones, y "Nuevo cristal" solo cambia la semilla. Para no saturar el navegador hay un máximo de 80 000 dislocaciones por campo.

### Paso 4. El reactivo: cuándo revela y qué tan rápido disuelve — `etch()`

**Fuerza motriz.** La subsaturación σ del reactivo da una fuerza motriz para disolver:

```
Δg = kT σ / Ω
```

**Umbral de revelado (Cabrera–Levine).** La energía elástica por unidad de longitud de la dislocación es

```
E0 = μ b² / (4π K)
```

con K = 1 para tornillo y K = 1 − ν para borde. Para que el hueco sobre la dislocación crezca y se forme una figura, Δg debe superar el valor crítico

```
Δg_c = π γ² / (2 E0)
```

donde γ es la energía del escalón. El programa lo convierte en una subsaturación crítica σ_c para cada tipo. Como las dislocaciones de borde almacenan más energía (K < 1), su σ_c es menor: con un reactivo débil solo se revelan las de borde.

**Tres velocidades:**

| Velocidad | Fórmula | Qué representa |
| --- | --- | --- |
| v_l (escalones) | βΩc_eq (1 − e^−σ) | Qué tan rápido se aleja de la dislocación el borde de cada capa disuelta. Da el **ancho** de la figura. |
| v_s (superficie) | a (π J_s v_l² / 3)^(1/3) | Qué tan rápido baja la superficie perfecta, donde para disolver hay que abrir huecos nuevos. La tasa con que se abren es J_s = J0 exp(−π a γ² Ω / ((kT)² σ)). |
| v_d (sobre la dislocación) | a v_l Δg / γ | Qué tan rápido se profundiza el hueco sobre la línea. Solo aplica si σ ≥ σ_c; si no, v_d = v_s y no se forma figura. |

### Paso 5. Cómo crece cada figura — `advance()`, `grow()`, `replay()`

Cada inmersión se guarda en un historial con su duración y sus velocidades. Durante una inmersión de duración Δt, cada figura crece solo el tiempo g que pasa después de su tiempo de inducción:

```
w += v_l · g                (semiancho de la base cuadrada)
h += (v_d − v_s) · g        (profundidad respecto a la superficie)
```

Así se forma una pirámide hueca de pendiente tan α = (v_d − v_s)/v_l. Al mismo tiempo, la superficie entera baja v_s · Δt. Esa disolución acumulada D_s se usa para estimar la rugosidad de fondo como √(a · D_s): cuanto más se ataca, más "ruido" hay entre las figuras.

El historial sirve para que, si se mueve el campo o se cambia el objetivo, el programa genere las dislocaciones de la nueva zona y les aplique otra vez todas las inmersiones (`replay()`). De esta forma el resultado no depende de en qué momento se movió el campo.

### Paso 6. El microscopio: qué se alcanza a ver — `optics()`, `count()`

- **Campo de visión:** diámetro D = 18 mm / M, el número de campo de un ocular común dividido entre el aumento del objetivo.
- **Resolución:** δ = 0.61 λ / NA con λ = 0.55 µm. También se toma en cuenta que la imagen tiene un número finito de puntos (D/700), y se usa el mayor de los dos valores, δ_ef.

Una figura **se cuenta** solo si cumple tres condiciones:

1. **Es más grande que la resolución:** 2w ≥ δ_ef.
2. **Sobresale del ruido:** su profundidad es al menos el triple de la rugosidad, h ≥ 3·rugosidad.
3. **Tiene contraste:** su pendiente no es casi plana, h/w ≥ 0.03. Por eso una figura que crece a lo ancho pero no a lo hondo desaparece.

### Paso 7. Figuras que se juntan — `count()`

Las figuras son cuadrados de semiancho w. Dos figuras visibles i y j se tocan si

```
|x_i − x_j| < w_i + w_j   y   |y_i − y_j| < w_i + w_j
```

y en el microscopio se ven como una sola mancha. El programa las agrupa con un algoritmo de **unión-búsqueda**. Para no comparar todas las parejas, primero reparte las figuras en una rejilla de celdas de tamaño 2·w_max y solo compara figuras de celdas vecinas.

- El número contado **N** es el número de grupos.
- En el campo, los grupos de una sola figura se marcan en verde y los fusionados en naranja.
- Como comprobación, el programa calcula además la aproximación analítica Σ exp(−16 ρ w²): la probabilidad de que ninguna otra figura caiga en el cuadrado de lado 4w alrededor de cada una. Es la línea delgada de la gráfica.

### Paso 8. Resultados — `panels()`, `refresh()`

- **Densidad estimada:** ρ̂ = N / A_campo, con A_campo = π (D/2)², el área real del campo observado.
- **Incertidumbre:** el conteo se muestra como N ± √N (estadística de Poisson).
- **Eficiencia:** N dividido entre el número real de dislocaciones en el campo, que el programa sí conoce.
- **Tiempo de fusión:** el panel estima en cuánto tiempo empiezan a tocarse figuras vecinas, t ≈ 1/(4 v_l √ρ), usando que su separación típica es 1/√ρ.
- **Gráfica:** N contra el tiempo de ataque acumulado. La línea punteada es el número real de dislocaciones.

### Paso 9. Repetir la práctica — `startProto()`, `protoNext()`, `protoRecord()`

Este botón no usa los datos del reporte. Solo reproduce el **procedimiento**:

1. Pone los parámetros por defecto, el objetivo de 4× y el campo a 1.2 mm o 3 mm del golpe (según la opción elegida).
2. Muestra original: seis inmersiones de 5 s, con una foto después de cada una (5 a 30 s).
3. Cambia a una muestra nueva: otra semilla con el mismo golpe.
4. Fotos a 35, 40 y 45 s, con dos formas de interpretarlo:
   - **A:** la muestra nueva se ataca 5 s por paso desde cero (las etiquetas 35, 40 y 45 corresponden a 5, 10 y 15 s reales).
   - **B:** un ataque inicial de 35 s y luego +5 s, +5 s.

En cada foto la tabla registra N, el número real de dislocaciones, la eficiencia y dos densidades:

- la calculada con el área real del campo, que es la correcta;
- la calculada como en el reporte, N · 40² / 0.475 cm².

Así se puede ver cuánto difieren.

### Mapa de funciones

| Función | Qué hace |
| --- | --- |
| `read()` | Lee los controles y actualiza sus etiquetas. |
| `golpe()`, `tauAt()` | Presión de contacto, esfuerzo cortante y radio de la zona plástica. |
| `rhoIso()`, `arms()`, `rhoAt()` | Densidad de dislocaciones en cada punto, con forma de roseta y tipo por brazo. |
| `generate()` | Sortea las dislocaciones del campo (Poisson + rechazo) con su tipo y tiempo de inducción. |
| `etch()` | Umbrales de Cabrera–Levine y velocidades v_l, v_s, v_d. |
| `advance()`, `grow()`, `replay()` | Avanza el ataque, hace crecer las figuras y reaplica el historial. |
| `optics()` | Campo de visión y resolución del objetivo. |
| `count()` | Visibilidad, fusión por unión-búsqueda y conteo. |
| `drawField()`, `drawMini()`, `drawChart()` | Dibujan el campo del microscopio, el mapa del cristal y la gráfica. |
| `panels()`, `refresh()` | Muestran los valores de cada paso y guardan el punto en la gráfica. |
| `startProto()`, `protoNext()`, `protoRecord()` | Ejecutan el protocolo de la práctica y llenan su tabla. |

## Limitaciones

- Los valores por defecto de γ, βΩc_eq, J0, θ y x̄ son órdenes de magnitud ilustrativos, no medidos. El simulador predice tendencias, no valores absolutos.
- Las figuras son pirámides cuadradas simétricas. No se modelan líneas de dislocación inclinadas, la difusión del reactivo ni cambios de temperatura.
- El esfuerzo del golpe usa una caída aproximada en 1/r² y una distribución simplificada de los brazos de la roseta.
- La rugosidad de fondo y el criterio de contraste (h/w ≥ 0.03) son estimaciones sencillas, no un modelo óptico completo.

# Método de Müller: Raíces Complejas

El **método de Müller** es una generalización del método de la secante que permite encontrar tanto **raíces reales como complejas** de una función continua $f(x)$.

El método requiere **3 aproximaciones iniciales** a una raíz $r$: sean $p_0$, $p_1$ y $p_2$ dichas aproximaciones. Consiste en obtener la ecuación de la **parábola** que pasa por los puntos $(p_0, f_0)$, $(p_1, f_1)$ y $(p_2, f_2)$, y calcular su intersección con el eje $x$ para obtener una nueva aproximación $p_3$.

El proceso se repite realizando el siguiente desplazamiento:

$$
p_3 \to p_2, \qquad p_2 \to p_1, \qquad p_1 \to p_0
$$

$$
E_{\text{abs}} = \vert{}p_3 - p_2\vert{}, \qquad E_{\text{rel}} = \frac{\vert{}p_3 - p_2\vert{}}{\vert{}p_3\vert{}}
$$

---

## Requisitos para aplicar el método

1. **Tres aproximaciones iniciales distintas:** Se deben proporcionar $p_0$, $p_1$ y $p_2$ distintos entre sí para poder construir una única parábola interpolante.
2. **Evaluación en complejos (si aplica):** Si el discriminante $b^2 - 4ac < 0$, el método continúa en el plano complejo para aproximar raíces complejas conjugadas.
3. **Denominador no nulo:** El denominador de la fórmula cuadrática racionalizada $b \pm \sqrt{b^2 - 4ac}$ debe ser distinto de cero.

---

## Demostración matemática del método

### Paso 1: Planteamiento de la parábola interpolante

Sea el polinomio cuadrático centrado en $p_2$:

$$
P(x) = a(x - p_2)^2 + b(x - p_2) + c
$$

Evaluando $P(x)$ en $p_0$, $p_1$ y $p_2$ respectivamente ($f_i = f(p_i)$):

$$
\begin{aligned}
a(p_0 - p_2)^2 + b(p_0 - p_2) + c &= f_0 \\
a(p_1 - p_2)^2 + b(p_1 - p_2) + c &= f_1 \\
c &= f_2
\end{aligned}
$$

Sustituyendo $c = f_2$, el sistema lineal $2 \times 2$ a resolver para $a$ y $b$ es:

$$
\begin{aligned}
a(p_0 - p_2)^2 + b(p_0 - p_2) &= f_0 - f_2 \\
a(p_1 - p_2)^2 + b(p_1 - p_2) &= f_1 - f_2
\end{aligned}
$$

---

### Paso 2: Obtención de $a$ y $b$ por determinantes (Regla de Cramer)

El determinante principal del sistema es:

$$
\Delta = \begin{vmatrix} (p_0 - p_2)^2 & p_0 - p_2 \\ (p_1 - p_2)^2 & p_1 - p_2 \end{vmatrix} = (p_0 - p_2)^2(p_1 - p_2) - (p_1 - p_2)^2(p_0 - p_2)
$$

Factorizando $(p_0 - p_2)(p_1 - p_2)$:

$$
\Delta = (p_0 - p_2)(p_1 - p_2)\bigl[(p_0 - p_2) - (p_1 - p_2)\bigr] = (p_0 - p_2)(p_1 - p_2)(p_0 - p_1)
$$

Aplicando la regla de Cramer para $a$:

$$
a = \frac{\begin{vmatrix} f_0 - f_2 & p_0 - p_2 \\ f_1 - f_2 & p_1 - p_2 \end{vmatrix}}{\Delta} = \frac{(p_1 - p_2)(f_0 - f_2) - (p_0 - p_2)(f_1 - f_2)}{(p_0 - p_2)(p_1 - p_2)(p_0 - p_1)}
$$

Aplicando la regla de Cramer para $b$:

$$
b = \frac{\begin{vmatrix} (p_0 - p_2)^2 & f_0 - f_2 \\ (p_1 - p_2)^2 & f_1 - f_2 \end{vmatrix}}{\Delta} = \frac{(p_0 - p_2)^2(f_1 - f_2) - (p_1 - p_2)^2(f_0 - f_2)}{(p_0 - p_2)(p_1 - p_2)(p_0 - p_1)}
$$

Y directamente de la tercera ecuación:

$$
c = f_2
$$

---

### Paso 3: Intersección de la parábola con el eje $x$

Ahora resolvemos $P(x) = 0$:

$$
a(x - p_2)^2 + b(x - p_2) + c = 0
$$

Hacemos el cambio de variable $u = x - p_2$:

$$
au^2 + bu + c = 0
$$

Aplicando la fórmula general y racionalizando el numerador para evitar errores de cancelación:

$$
u = \frac{-b \pm \sqrt{b^2 - 4ac}}{2a} \cdot \frac{-b \mp \sqrt{b^2 - 4ac}}{-b \mp \sqrt{b^2 - 4ac}} = \frac{b^2 - (b^2 - 4ac)}{2a\bigl(-b \mp \sqrt{b^2 - 4ac}\bigr)} = \frac{-2c}{b \pm \sqrt{b^2 - 4ac}}
$$

Regresando a la variable original ($x - p_2 = u$), la nueva aproximación $p_3$ es:

$$
p_3 = p_2 - \frac{2c}{b \pm \sqrt{b^2 - 4ac}}
$$

Se selecciona la raíz más cercana a $p_2$. $\therefore$ Se elige el signo de modo que el **denominador sea el más grande** en magnitud ($\vert{}b + \sqrt{b^2 - 4ac}\vert{}$ vs $\vert{}b - \sqrt{b^2 - 4ac}\vert{}$).

---

## ¿Cómo funcionan las iteraciones en la tabla?

Al igual que el método de la secante, el método de Müller es un **método abierto** y su tabla actualiza las aproximaciones desplazando los puntos en cada fila $i$:

1. **Puntos iniciales ($p_0$, $p_1$ y $p_2$):** En la primera fila ($i = 0$), se colocan las tres aproximaciones iniciales propuestas.
2. **Cálculo de coeficientes y nueva aproximación ($p_3$):** Se evalúa $f_0 = f(p_0)$, $f_1 = f(p_1)$ y $f_2 = f(p_2)$, se calculan $a$, $b$ y $c$, y se obtiene $p_3$ eligiendo el denominador de mayor magnitud.
3. **Evaluación y error (`f(p3)`, `err`):** Se evalúa $f(p_3)$ y se registra el error absoluto $\text{err} = \vert{}p_3 - p_2\vert{}$.
4. **Actualización para la siguiente fila ($i + 1$):** Sin importar los signos, los puntos se recorren una posición hacia la izquierda:
   * $p_{0,\text{nuevo}} = p_{1,\text{anterior}}$
   * $p_{1,\text{nuevo}} = p_{2,\text{anterior}}$
   * $p_{2,\text{nuevo}} = p_{3,\text{anterior}}$
5. **Criterio de paro:** El algoritmo se detiene cuando $\text{err} \le \text{Tolerancia}$, cuando $f(p_3) = 0$, o al alcanzar el máximo de iteraciones.

---

## Ejemplo de aplicación

Encontrar una aproximación a la raíz de la función:

$$
f(x) = x^3 - x - 2
$$

utilizando los puntos iniciales $p_0 = 0$, $p_1 = 1$ y $p_2 = 2$, con una tolerancia de $1 \times 10^{-6}$.

### Análisis de las primeras iteraciones:

* **Iteración $0$:**
  * Puntos actuales: $p_0 = 0$, $p_1 = 1$, $p_2 = 2$
  * Evaluamos en la función:
    * $f_0 = (0)^3 - 0 - 2 = -2$
    * $f_1 = (1)^3 - 1 - 2 = -2$
    * $f_2 = (2)^3 - 2 - 2 = 4$
  * Calculamos $\Delta$, $a$, $b$ y $c$:
    * $\Delta = (0 - 2)(1 - 2)(0 - 1) = (-2)(-1)(-1) = -2$
    * $a = \frac{(1 - 2)(-2 - 4) - (0 - 2)(-2 - 4)}{-2} = \frac{(-1)(-6) - (-2)(-6)}{-2} = \frac{6 - 12}{-2} = 3$
    * $b = \frac{(0 - 2)^2(-2 - 4) - (1 - 2)^2(-2 - 4)}{-2} = \frac{4(-6) - 1(-6)}{-2} = \frac{-24 + 6}{-2} = 9$
    * $c = f_2 = 4$
  * Calculamos $p_3$ (como $b = 9 > 0$, el denominador mayor es $9 + \sqrt{9^2 - 4(3)(4)} = 9 + \sqrt{33} \approx 14.744563$):
    $$
    p_3 = 2 - \frac{2(4)}{9 + \sqrt{33}} \approx 2 - \frac{8}{14.744563} \approx 1.457427
    $$
  * Error: $\vert{}1.457427 - 2\vert{} \approx 0.542573$

* **Iteración $1$:**
  * Desplazamos los puntos: $p_0 = 1$, $p_1 = 2$, $p_2 = 1.457427$
  * Evaluaciones: $f_0 = -2$, $f_1 = 4$, $f_2 \approx -0.361715$
  * Coeficientes: $a \approx 4.457427$, $b \approx 5.620469$, $c \approx -0.361715$
  * Nueva aproximación:
    $$
    p_3 = 1.457427 - \frac{2(-0.361715)}{5.620469 + 6.167572} \approx 1.518797
    $$
  * Error: $\vert{}1.518797 - 1.457427\vert{} \approx 0.061370$

### Tabla de iteraciones

| Iteración ($i$) | $p_0$ | $p_1$ | $p_2$ | $p_3$ | $f(p_3)$ | $\text{err}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.000000$ | $1.000000$ | $2.000000$ | $1.457427$ | $-0.361715$ | $0.542573$ |
| $1$ | $1.000000$ | $2.000000$ | $1.457427$ | $1.518797$ | $-0.015321$ | $0.061370$ |
| $2$ | $2.000000$ | $1.457427$ | $1.518797$ | $1.521366$ | $-0.000079$ | $0.002570$ |
| $3$ | $1.457427$ | $1.518797$ | $1.521366$ | $1.521380$ | $0.000000$ | $0.000013$ |
| $4$ | $1.518797$ | $1.521366$ | $1.521380$ | $1.521380$ | $0.000000$ | $0.000000$ |

**Resultado final:** Tras $5$ iteraciones ($i = 0$ a $i = 4$), se obtiene la aproximación a la raíz $p \approx 1.521380$.

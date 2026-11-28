# Método de Punto Fijo

Una función $g(x) \in C_{[a, b]}$ tiene un **punto fijo** $p$ en $[a, b]$ si:

$$
g(p) = p
$$

Los valores $p$ donde la gráfica de $g(x)$ se intersecta con la recta identidad $y = x$ son los puntos fijos de $g(x)$.

El problema de obtener una raíz de $f(x) = 0$ se puede transformar en un problema de obtener un punto fijo. Para encontrar las raíces debemos usar una función $g(x)$ tal que $g(x) = x$, que tenga sus puntos fijos en los mismos valores de $x$ que las raíces de la función original $f(x)$.

### Ejemplo de transformación algebraica

Obtener la raíz de $f(x) = 3x^2 - 8$ es equivalente a obtener los puntos fijos de $g(x)$ mediante distintas manipulaciones algebraicas:

* **a) Despejando un factor $x$:**
  $$
  3x^2 - 8 = 0 \implies 3x^2 = 8 \implies x^2 = \frac{8}{3} \implies x \cdot x = \frac{8}{3} \implies g(x) = \frac{8}{3x}
  $$
  Se tendría que obtener un punto fijo de $g(x) = \frac{8}{3x}$.

* **b) Sumando $x$ en ambos lados:**
  $$
  3x^2 - 8 = 0 \implies 3x^2 + x - 8 = x \implies g(x) = 3x^2 + x - 8
  $$

> **Nota:** No cualquier despeje $g(x)$ converge al iterar; para garantizar que el método funcione se deben verificar las condiciones del siguiente teorema.

---

## Teorema: Existencia y unicidad de un punto fijo

Sea $g(x) \in C_{[a, b]}$ y derivable en $[a, b]$, entonces:

1. **Existencia:** Si $g(x) \in [a, b],\; \forall x \in [a, b]$, entonces $g(x)$ tiene **al menos un punto fijo** en $[a, b]$ *(gráficamente, la curva $g(x)$ permanece dentro de la caja $[a, b] \times [a, b]$ y cruza la recta $y = x$)*.
2. **Unicidad:** Si $g'(x)$ existe en $[a, b]$ y además $\vert{}g'(x)\vert{} \le k < 1$ en $[a, b]$, entonces la función $g(x)$ tiene un **único punto fijo** en $[a, b]$.

### Demostración de la existencia

Sea $h(x) = g(x) - x$. Supongamos que $g(a) \neq a$ y $g(b) \neq b$. Como $g(x) \in [a, b]$:

$$
\begin{aligned}
h(a) &= g(a) - a > 0 \\
h(b) &= g(b) - b < 0
\end{aligned}
\implies h(a) \cdot h(b) < 0
$$

Por el Teorema del Valor Intermedio:

$$
\therefore \exists\, p \in (a, b) \text{ tal que } h(p) = 0 \iff g(p) - p = 0 \iff g(p) = p
$$

### Recordatorio: Teorema del Valor Medio

Sea $f$ una función continua y derivable en $[a, b]$, entonces $\exists\, \xi \in [a, b]$ tal que la recta tangente en $\xi$ y la secante entre los extremos son paralelas ($f'(\xi) = m$):

$$
\frac{f(b) - f(a)}{b - a} = f'(\xi)
$$

### Demostración de la unicidad

Supongamos por contradicción que existen dos puntos fijos $p$ y $q$ en $[a, b]$, con $p \neq q$:

$$
\vert{}p - q\vert{} = \vert{}g(p) - g(q)\vert{} \qquad \text{(I)}
$$

Por el Teorema del Valor Medio, $\exists\, \xi \in [p, q]$ tal que:

$$
\frac{g(p) - g(q)}{p - q} = g'(\xi) \iff \vert{}g(p) - g(q)\vert{} = \vert{}p - q\vert{}\,\vert{}g'(\xi)\vert{} \qquad \text{(II)}
$$

Sustituyendo $\text{(II)}$ en $\text{(I)}$:

$$
\vert{}p - q\vert{} = \vert{}p - q\vert{} \cdot \vert{}g'(\xi)\vert{} \le \vert{}p - q\vert{} \cdot k < \vert{}p - q\vert{} \quad \text{(Contradicción)}
$$

$$
\therefore p = q
$$

---

## Teorema de la convergencia

Sea $g(x)$ una función continua y derivable tal que $g(x) \in [a, b],\; \forall x \in [a, b]$ y $\vert{}g'(x)\vert{} \le k < 1$ en $[a, b]$, entonces la sucesión $p_{n+1} = g(p_n)$ converge al único punto fijo $p$ de $g$ en $[a, b]$, $\forall p_0 \in [a, b]$.

### Demostración

Aplicando el Teorema del Valor Medio entre $p_{n-1}$ y $p$, existe $\xi \in [a, b]$ tal que $\left\vert{}\frac{g(p_{n-1}) - g(p)}{p_{n-1} - p}\right\vert{} = \vert{}g'(\xi)\vert{} \le k < 1$:

$$
\begin{aligned}
\therefore \vert{}p_n - p\vert{} &= \vert{}g(p_{n-1}) - g(p)\vert{} = \vert{}g'(\xi)\vert{}\,\vert{}p_{n-1} - p\vert{} \le k\vert{}p_{n-1} - p\vert{} \\
&\le k \cdot k\vert{}p_{n-2} - p\vert{} \le k^2\vert{}p_{n-2} - p\vert{} \le \dots \le k^n\vert{}p_0 - p\vert{}
\end{aligned}
$$

Tomando el límite cuando $n \to \infty$ (como $0 \le k < 1$, se cumple $k^n \to 0$):

$$
\lim_{n \to \infty} \vert{}p_n - p\vert{} \le \lim_{n \to \infty} k^n \vert{}p_0 - p\vert{} = 0 \implies p_n \xrightarrow[n \to \infty]{} p
$$

### Cota del número de iteraciones ($n$)

Para garantizar un error máximo $\varepsilon$, el número de iteraciones necesarias se acota con:

$$
n \ge \frac{\ln\left(\dfrac{\varepsilon}{\max\{\vert{}p_0 - a\vert{},\, \vert{}p_0 - b\vert{}\}}\right)}{\ln(k)}
$$

---

## ¿Cómo funcionan las iteraciones en la tabla?

Partiendo de una aproximación inicial $p_0 \in [a, b]$, se calcula iterativamente $p_{i+1} = g(p_i)$:

1. **Columna `pi`:** Registra la aproximación actual $p_i$. En la fila inicial ($i = 0$) toma el valor $p_0$, y en cada fila siguiente toma el valor `g(pi)` de la fila anterior.
2. **Columna `g(pi)`:** Evalúa $g(p_i)$, que corresponde a la nueva aproximación $p_{i+1}$.
3. **Columna `absErr`:** Registra el error absoluto entre aproximaciones consecutivas:
   $$
   \text{absErr} = \vert{}g(p_i) - p_i\vert{}
   $$
4. **Criterio de paro:** El método termina cuando $\text{absErr} \le \text{Tolerancia}$ o se alcanza el máximo de iteraciones.

---

## Ejemplo de aplicación

Use una manipulación algebraica para mostrar que $g(x)$ tiene un punto fijo en $p$ precisamente cuando $f(p) = 0$ para:

$$
f(x) = x^4 + 2x^2 - x - 3
$$

en el intervalo $[1, 1.2]$ con tolerancia $1 \times 10^{-4}$ y $p_0 = 1$.

### Solución y verificación de hipótesis

1. **Despeje algebraico:**
   $$
   x^4 + 2x^2 - x - 3 = 0 \implies x^4 = 3 + x - 2x^2 \implies x = (3 + x - 2x^2)^{1/4}
   $$
   Por lo tanto:
   $$
   g(x) = (3 + x - 2x^2)^{1/4}
   $$

2. **Primera condición (Existencia):** En el intervalo $[1, 1.2]$, todos los valores de $g(x)$ permanecen dentro de $[1, 1.2]$ ($g([1, 1.2]) \approx [1.069, 1.189] \subset [1, 1.2]$). *Cumple la primera condición.*

3. **Segunda condición (Unicidad):** Evaluando la derivada en los extremos, $\vert{}g'(x)\vert{} \le 0.8 < 1$ para todo $x \in [1, 1.2]$. *Cumple la segunda condición.*

4. **Conclusión:** $\therefore g$ tiene un único punto fijo en $[1, 1.2]$ y la sucesión $p_{n+1} = g(p_n)$ converge $\forall p_0 \in [1, 1.2]$.

### Primeras iteraciones (con $p_0 = 1$)

* **Iteración $0$:** $p_0 = 1.000000 \implies g(p_0) = (3 + 1 - 2(1)^2)^{1/4} = 2^{1/4} \approx 1.189207$, $\text{absErr} = 0.189207$
* **Iteración $1$:** $p_1 = 1.189207 \implies g(p_1) = (3 + 1.189207 - 2(1.189207)^2)^{1/4} \approx 1.080058$, $\text{absErr} = 0.109149$
* **Iteración $2$:** $p_2 = 1.080058 \implies g(p_2) \approx 1.149671$, $\text{absErr} = 0.069614$

### Tabla de iteraciones

| Iteración ($i$) | $p_i$ | $g(p_i)$ | $\text{absErr}$ |
| :---: | :---: | :---: | :---: |
| $0$ | $1.000000$ | $1.189207$ | $0.189207$ |
| $1$ | $1.189207$ | $1.080058$ | $0.109149$ |
| $2$ | $1.080058$ | $1.149671$ | $0.069614$ |
| $3$ | $1.149671$ | $1.107821$ | $0.041851$ |
| $4$ | $1.107821$ | $1.133932$ | $0.026112$ |
| $5$ | $1.133932$ | $1.118003$ | $0.015929$ |
| $\vdots$ | $\vdots$ | $\vdots$ | $\vdots$ |
| $14$ | $1.123998$ | $1.124200$ | $0.000202$ |
| $15$ | $1.124200$ | $1.124076$ | $0.000124$ |
| $16$ | $1.124076$ | $1.124152$ | $0.000077$ |

**Resultado final:** Con $p_0 = 1$, tras $17$ iteraciones ($i = 0$ a $i = 16$) se obtiene la aproximación al punto fijo $p \approx 1.124152$ con $\text{absErr} \approx 0.000077 < 10^{-4}$.

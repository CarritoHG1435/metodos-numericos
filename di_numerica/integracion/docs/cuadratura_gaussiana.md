# Integración por Cuadratura Gaussiana

Los métodos de integración vistos previamente (Trapecio, Simpson 1/3 y Simpson 3/8) parten del polinomio interpolante de Lagrange usando nodos igualmente espaciados, y se conocen como **fórmulas cerradas de Newton-Cotes**.

Todas las fórmulas de cuadratura tienen la forma general:

$$
\int_a^b f(x)\,dx \approx \sum_{i = 1}^{n} c_i\,f(x_i) \qquad \text{(I)}
$$

* En Simpson 1/3 se usa un polinomio de grado $2$ (error en $f'''(\xi)$ o $f^{(4)}(\xi)$, exacto hasta grado $\le 3$); en Simpson 3/8 se usa grado $3$ (exacto hasta grado $\le 3$).
* En la **Cuadratura Gaussiana**, los nodos $x_1, x_2, \dots, x_n$ **no se fijan equiespaciados**, sino que se seleccionan junto con los pesos $c_1, c_2, \dots, c_n$ para minimizar el error y maximizar el grado de exactitud.

---

## Grado de precisión ($2n - 1$)

En la ecuación $\text{(I)}$ existen **$2n$ incógnitas**:
* $n$ nodos: $x_1, x_2, \dots, x_n$
* $n$ pesos: $c_1, c_2, \dots, c_n$

Al contar con $2n$ grados de libertad, es posible exigir que la fórmula sea **exacta** para cualquier polinomio de grado a lo sumo $2n - 1$:

$$
P(x) = a_0 + a_1 x + a_2 x^2 + \dots + a_{2n - 1} x^{2n - 1}
$$

es decir:

$$
\int_a^b P(x)\,dx = \sum_{i = 1}^{n} c_i\,P(x_i)
$$

---

## Deducción para $n = 2$ en el intervalo estándar $[-1, 1]$

Consideremos $[a, b] = [-1, 1]$ con $n = 2$:

$$
\int_{-1}^{1} f(x)\,dx \approx c_1 f(x_1) + c_2 f(x_2) \qquad \text{(II)}
$$

Se requiere que $\text{(II)}$ sea exacta para todo polinomio cúbico $P(x) = a_0 + a_1 x + a_2 x^2 + a_3 x^3$. Por linealidad de la integral, basta exigir exactitud para la base $\{1, x, x^2, x^3\}$:

* **a) Si $f(x) = 1$:**
  $$
  \int_{-1}^{1} 1\,dx = 2 = c_1 + c_2
  $$
* **b) Si $f(x) = x$:**
  $$
  \int_{-1}^{1} x\,dx = 0 = c_1 x_1 + c_2 x_2
  $$
* **c) Si $f(x) = x^2$:**
  $$
  \int_{-1}^{1} x^2\,dx = \left.\frac{x^3}{3}\right|_{-1}^{1} = \frac{2}{3} = c_1 x_1^2 + c_2 x_2^2
  $$
* **d) Si $f(x) = x^3$:**
  $$
  \int_{-1}^{1} x^3\,dx = 0 = c_1 x_1^3 + c_2 x_2^3
  $$

### Resolución del sistema

1. De **(a)**: $c_1 = 2 - c_2$. Sustituyendo en **(b)**:
   $$
   (2 - c_2)x_1 + c_2 x_2 = 0 \implies 2x_1 = c_2(x_1 - x_2) \implies c_2 = \frac{2x_1}{x_1 - x_2}
   $$
2. Multiplicando **(c)** por $(-x_1)$ y sumando **(d)**:
   $$
   c_2 x_2^2(x_2 - x_1) = -\frac{2}{3}x_1
   $$
   Como $c_2(x_2 - x_1) = -2x_1$, resulta $-2x_1 x_2^2 = -\frac{2}{3}x_1 \implies x_2^2 = \frac{1}{3} \implies x_2 = \sqrt{\frac{1}{3}} = \frac{\sqrt{3}}{3}$.
3. Restando $x_1\cdot\text{(b)}$ de **(c)**:
   $$
   c_2 x_2(x_2 - x_1) = \frac{2}{3} \implies -2x_1 x_2 = \frac{2}{3} \implies x_1 = -\frac{1}{3x_2} = -\frac{\sqrt{3}}{3}
   $$
4. Sustituyendo $x_1$ y $x_2$ en $c_2$ y $c_1$:
   $$
   c_2 = 1, \qquad c_1 = 2 - 1 = 1
   $$

### Fórmula de Cuadratura Gaussiana para $n = 2$

$$
\int_{-1}^{1} f(x)\,dx \approx f\!\left(-\frac{\sqrt{3}}{3}\right) + f\!\left(\frac{\sqrt{3}}{3}\right)
$$

---

## Nodos y pesos de Gauss-Legendre en $[-1, 1]$

Los nodos $t_i$ (raíces del polinomio de Legendre $P_n(t)$ de grado $n$) y sus pesos $c_i$ se obtienen aparte y se tabulan hasta grado $n = 5$:

| $n$ | Grado exacto ($2n - 1$) | Nodos $t_i$ | Pesos $c_i$ |
| :---: | :---: | :--- | :--- |
| $2$ | $3$ | $\pm\dfrac{\sqrt{3}}{3} \approx \pm 0.5773502692$ | $1,\; 1$ |
| $3$ | $5$ | $0$, $\;\pm\sqrt{\dfrac{3}{5}} \approx \pm 0.7745966692$ | $\dfrac{8}{9} = 0.\overline{8}$, $\;\dfrac{5}{9} = 0.\overline{5}$ |
| $4$ | $7$ | $\pm 0.3399810436$, $\;\pm 0.8611363116$ | $0.6521451549$, $\;0.3478548451$ |
| $5$ | $9$ | $0$, $\;\pm 0.5384693101$, $\;\pm 0.9061798459$ | $0.5688888889$, $\;0.4786286705$, $\;0.2369268851$ |

---

## Cambio de intervalo: de $[a, b]$ a $[-1, 1]$

Para aplicar la Cuadratura Gaussiana en un intervalo arbitrario $[a, b] \neq [-1, 1]$, se realiza una transformación lineal mediante la recta $\mathcal{L}$ que pasa por $(a, -1)$ y $(b, 1)$:

$$
m = \frac{1 - (-1)}{b - a} = \frac{2}{b - a}
$$

Ecuación punto-pendiente con $(a, -1)$:

$$
\frac{t + 1}{x - a} = \frac{2}{b - a} \implies x = \frac{(t + 1)(b - a)}{2} + a = \frac{b - a}{2}\,t + \frac{a + b}{2}
$$

Diferenciando respecto a $t$:

$$
dx = \frac{b - a}{2}\,dt
$$

Verificación de extremos: si $t = -1 \implies x = a$; si $t = 1 \implies x = b$. Sustituyendo en la integral:

$$
\int_a^b f(x)\,dx = \int_{-1}^{1} f\!\left(\frac{(t + 1)(b - a)}{2} + a\right)\frac{b - a}{2}\,dt \approx \frac{b - a}{2}\sum_{i = 1}^{n} c_i\,f\!\left(\frac{(t_i + 1)(b - a)}{2} + a\right)
$$

---

## Ejemplos desarrollados (del apunte)

### Ejemplo 1: Intervalo $[-1, 1]$ con $n = 2$

Si $f(x) = 3x - x^2 + x^3$, obtener $\int_{-1}^{1} f(x)\,dx$ con $n = 2$:

* Evaluando en $x_1 = -\frac{\sqrt{3}}{3} \approx -0.577350$ y $x_2 = \frac{\sqrt{3}}{3} \approx 0.577350$:
  * $f(x_1) \approx -2.257834$
  * $f(x_2) \approx 1.591168$
* Resultado:
  $$
  \int_{-1}^{1} (3x - x^2 + x^3)\,dx \approx 1(-2.257834) + 1(1.591168) = -0.666667 = -\frac{2}{3}
  $$
  *(El resultado es exacto porque el polinomio tiene grado $3 \le 2(2) - 1$.)*

### Ejemplo 2: Intervalo $[2, 5]$ con $n = 3$

Obtener $\int_2^5 x^2 \operatorname{sen}(3x - 2)\,dx$ aplicando Cuadratura Gaussiana con $n = 3$.

1. **Cambio de variable** ($a = 2$, $b = 5$):
   $$
   x = \frac{(t + 1)(5 - 2)}{2} + 2 = \frac{3}{2}t + \frac{7}{2}, \qquad dx = \frac{3}{2}\,dt
   $$
2. **Función transformada:**
   $$
   f\!\left(\frac{3}{2}t + \frac{7}{2}\right) = \left(\frac{3}{2}t + \frac{7}{2}\right)^2 \operatorname{sen}\!\left(\frac{9}{2}t + \frac{17}{2}\right)
   $$
3. **Evaluación en los $3$ nodos de Gauss-Legendre** ($c_1 = c_3 = \frac{5}{9}$, $c_2 = \frac{8}{9}$):
   * $t_1 = -\sqrt{3/5} \approx -0.774597 \implies x_1 \approx 2.338105 \implies f(x_1) \approx -5.219450$
   * $t_2 = 0 \implies x_2 = 3.5 \implies f(x_2) \approx 9.781467$
   * $t_3 = \sqrt{3/5} \approx 0.774597 \implies x_3 \approx 4.661895 \implies f(x_3) \approx -11.922810$
4. **Aproximación final:**
   $$
   \int_2^5 x^2 \operatorname{sen}(3x - 2)\,dx \approx \frac{3}{2}\left[\frac{5}{9}(-5.219450) + \frac{8}{9}(9.781467) + \frac{5}{9}(-11.922810)\right] \approx -1.243261
   $$

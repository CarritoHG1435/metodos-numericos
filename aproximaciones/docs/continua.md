# Aproximación Polinomial Continua por Mínimos Cuadrados

En lugar de aproximar una tabla discreta de puntos $(x_i, y_i)$, frecuentemente se conoce una **función continua** $f \in C[a, b]$ y se desea sustituirla en todo el intervalo $[a, b]$ por un polinomio $P_n(x)$ de grado $n$ que minimice el error cuadrático integrado.

---

## Planteamiento del problema

Dada una función continua $f \in C[a, b]$ y un grado $n \ge 0$, se busca el polinomio:

$$
P_n(x) = a_0 + a_1 x + a_2 x^2 + \dots + a_n x^n = \sum_{i=0}^{n} a_i x^i
$$

que minimice el **error cuadrático continuo** (norma $L^2$ al cuadrado) sobre $[a, b]$:

$$
E(a_0, a_1, \dots, a_n) = \int_{a}^{b} \bigl[f(x) - P_n(x)\bigr]^2\,dx = \int_{a}^{b} \left[f(x) - \sum_{i=0}^{n} a_i x^i\right]^2 dx
$$

---

## Deducción de las ecuaciones normales continuas

Para hallar el mínimo de $E(a_0, \dots, a_n)$ se anulan las $n + 1$ derivadas parciales $\dfrac{\partial E}{\partial a_j} = 0$ para $j = 0, 1, \dots, n$:

$$
\frac{\partial E}{\partial a_j} = \int_{a}^{b} 2\left[f(x) - \sum_{i=0}^{n} a_i x^i\right]\bigl(-x^j\bigr)\,dx = 0
$$

Dividiendo entre $-2$ y usando la linealidad de la integral se obtiene la **$j$-ésima ecuación normal**:

$$
\sum_{i=0}^{n} a_i \int_{a}^{b} x^{i+j}\,dx = \int_{a}^{b} x^j f(x)\,dx, \qquad j = 0, 1, \dots, n
$$

### Evaluación cerrada de los coeficientes de la matriz

Las integrales de la matriz del sistema se calculan analíticamente de manera exacta:

$$
\int_{a}^{b} x^q\,dx = \left.\frac{x^{q+1}}{q+1}\right|_{a}^{b} = \frac{b^{q+1} - a^{q+1}}{q+1}, \qquad q = i + j
$$

### Forma matricial

$$
\begin{pmatrix}
\displaystyle\int_a^b dx & \displaystyle\int_a^b x\,dx & \displaystyle\int_a^b x^2\,dx & \cdots & \displaystyle\int_a^b x^n\,dx \\[10pt]
\displaystyle\int_a^b x\,dx & \displaystyle\int_a^b x^2\,dx & \displaystyle\int_a^b x^3\,dx & \cdots & \displaystyle\int_a^b x^{n+1}\,dx \\[10pt]
\displaystyle\int_a^b x^2\,dx & \displaystyle\int_a^b x^3\,dx & \displaystyle\int_a^b x^4\,dx & \cdots & \displaystyle\int_a^b x^{n+2}\,dx \\[6pt]
\vdots & \vdots & \vdots & \ddots & \vdots \\[6pt]
\displaystyle\int_a^b x^n\,dx & \displaystyle\int_a^b x^{n+1}\,dx & \displaystyle\int_a^b x^{n+2}\,dx & \cdots & \displaystyle\int_a^b x^{2n}\,dx
\end{pmatrix}
\begin{pmatrix}
a_0 \\[6pt]
a_1 \\[6pt]
a_2 \\[6pt]
\vdots \\[6pt]
a_n
\end{pmatrix}
=
\begin{pmatrix}
\displaystyle\int_a^b f(x)\,dx \\[10pt]
\displaystyle\int_a^b x\,f(x)\,dx \\[10pt]
\displaystyle\int_a^b x^2 f(x)\,dx \\[6pt]
\vdots \\[6pt]
\displaystyle\int_a^b x^n f(x)\,dx
\end{pmatrix}
$$

---

## La matriz de Hilbert y el mal condicionamiento

En el caso particular $[a, b] = [0, 1]$, cada entrada de la matriz normal resulta:

$$
A_{j,i} = \int_{0}^{1} x^{i+j}\,dx = \frac{1}{i + j + 1}
$$

Esta matriz se conoce como la **matriz de Hilbert** $H_{n+1}$:

$$
H_{n+1} =
\begin{pmatrix}
1 & \frac{1}{2} & \frac{1}{3} & \cdots & \frac{1}{n+1} \\[4pt]
\frac{1}{2} & \frac{1}{3} & \frac{1}{4} & \cdots & \frac{1}{n+2} \\[4pt]
\frac{1}{3} & \frac{1}{4} & \frac{1}{5} & \cdots & \frac{1}{n+3} \\[4pt]
\vdots & \vdots & \vdots & \ddots & \vdots \\[4pt]
\frac{1}{n+1} & \frac{1}{n+2} & \frac{1}{n+3} & \cdots & \frac{1}{2n+1}
\end{pmatrix}
$$

Aunque es teóricamente simétrica e invertible para todo $n$, la matriz de Hilbert es famosamente **mal condicionada**: su número de condición $\kappa(H_{n+1})$ crece exponencialmente con $n$, por lo que pequeños errores de redondeo en las integrales $\int_a^b x^j f(x)\,dx$ pueden amplificarse fuertemente para grados altos ($n \ge 6$). En aplicaciones de grado elevado suele recurrirse a bases de **polinomios ortogonales** (como Legendre o Chebyshev) para diagonalizar el sistema normal.

---

## Ejemplo desarrollado (del apunte)

Aproximar la función:

$$
f(x) = \sin(\pi x), \qquad x \in [0, 2]
$$

mediante un polinomio cúbico $P_3(x) = a_0 + a_1 x + a_2 x^2 + a_3 x^3$ ($n = 3$).

### 1. Construcción de la matriz de momentos

Usando $\int_0^2 x^q\,dx = \dfrac{2^{q+1}}{q+1}$ para $q = 0, 1, \dots, 6$:

* $q = 0 \implies 2$
* $q = 1 \implies \dfrac{4}{2} = 2$
* $q = 2 \implies \dfrac{8}{3} = 2.\overline{6}$
* $q = 3 \implies \dfrac{16}{4} = 4$
* $q = 4 \implies \dfrac{32}{5} = 6.4$
* $q = 5 \implies \dfrac{64}{6} = \dfrac{32}{3} = 10.\overline{6}$
* $q = 6 \implies \dfrac{128}{7} \approx 18.285714$

### 2. Cálculo del vector del lado derecho $\int_0^2 x^j \sin(\pi x)\,dx$

Integrando por partes (o mediante cuadratura de alta precisión):

* $\int_0^2 \sin(\pi x)\,dx = 0$
* $\int_0^2 x\sin(\pi x)\,dx = -\dfrac{2}{\pi} \approx -0.636620$
* $\int_0^2 x^2\sin(\pi x)\,dx = -\dfrac{4}{\pi} \approx -1.273240$
* $\int_0^2 x^3\sin(\pi x)\,dx = -\dfrac{8}{\pi} + \dfrac{12}{\pi^3} \approx -2.159461$

### 3. Sistema aumentado y solución

$$
\left(\begin{array}{cccc|c}
2 & 2 & 2.\overline{6} & 4 & 0 \\
2 & 2.\overline{6} & 4 & 6.4 & -0.636620 \\
2.\overline{6} & 4 & 6.4 & 10.\overline{6} & -1.273240 \\
4 & 6.4 & 10.\overline{6} & 18.285714 & -2.159461
\end{array}\right)
$$

Resolviendo el sistema $4 \times 4$ se obtienen los coeficientes del apunte:

$$
a_0 \approx -0.203312, \qquad a_1 \approx 5.994522, \qquad a_2 \approx -8.686814, \qquad a_3 \approx 2.895605
$$

$$
P_3(x) \approx -0.203312 + 5.994522\,x - 8.686814\,x^2 + 2.895605\,x^3
$$

con un error cuadrático integrado $E = \int_0^2 [\sin(\pi x) - P_3(x)]^2\,dx \approx 0.008780$ (norma $\|f - P_3\|_{L^2} \approx 0.093703$) y número de condición $\kappa(A) \approx 1.04 \times 10^4$.

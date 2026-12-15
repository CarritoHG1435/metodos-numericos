# Aproximación Polinomial Discreta por Mínimos Cuadrados

Cuando la nube de puntos $(x_i, y_i)$ exhibe una curvatura que una recta no logra representar adecuadamente, se generaliza el enfoque lineal ajustando un **polinomio de grado $n$** (con $n < m$, donde $m$ es el número de datos).

---

## Planteamiento del problema

Dados $m$ puntos $(x_1, y_1), \dots, (x_m, y_m)$ y un grado elegido $n \ge 1$ (con al menos $n + 1$ abscisas distintas), se propone aproximar los datos mediante el polinomio:

$$
P_n(x) = a_0 + a_1 x + a_2 x^2 + \dots + a_n x^n = \sum_{j=0}^{n} a_j x^j
$$

El error cuadrático total depende de los $n + 1$ coeficientes desconocidos $a_0, a_1, \dots, a_n$:

$$
E(a_0, a_1, \dots, a_n) = \sum_{i=1}^{m} \bigl[y_i - P_n(x_i)\bigr]^2 = \sum_{i=1}^{m} \left(y_i - \sum_{j=0}^{n} a_j x_i^j\right)^2
$$

---

## Deducción del sistema de ecuaciones normales

Para minimizar $E(a_0, a_1, \dots, a_n)$ se iguala a cero cada derivada parcial con respecto a $a_k$ para $k = 0, 1, \dots, n$:

$$
\frac{\partial E}{\partial a_k} = \sum_{i=1}^{m} 2 \left(y_i - \sum_{j=0}^{n} a_j x_i^j\right)\bigl(-x_i^k\bigr) = 0
$$

Dividiendo entre $-2$ y separando las sumatorias:

$$
\sum_{i=1}^{m} x_i^k y_i - \sum_{i=1}^{m} \sum_{j=0}^{n} a_j x_i^{j+k} = 0
$$

Intercambiando el orden de las sumas se obtiene la **$k$-ésima ecuación normal**:

$$
\sum_{j=0}^{n} \left(\sum_{i=1}^{m} x_i^{j+k}\right) a_j = \sum_{i=1}^{m} x_i^k y_i, \qquad k = 0, 1, \dots, n
$$

---

## Forma matricial

Las $n + 1$ ecuaciones normales forman un sistema lineal simétrico $(n + 1) \times (n + 1)$:

$$
\begin{pmatrix}
m & \sum x_i & \sum x_i^2 & \cdots & \sum x_i^n \\
\sum x_i & \sum x_i^2 & \sum x_i^3 & \cdots & \sum x_i^{n+1} \\
\sum x_i^2 & \sum x_i^3 & \sum x_i^4 & \cdots & \sum x_i^{n+2} \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
\sum x_i^n & \sum x_i^{n+1} & \sum x_i^{n+2} & \cdots & \sum x_i^{2n}
\end{pmatrix}
\begin{pmatrix}
a_0 \\
a_1 \\
a_2 \\
\vdots \\
a_n
\end{pmatrix}
=
\begin{pmatrix}
\sum y_i \\
\sum x_i y_i \\
\sum x_i^2 y_i \\
\vdots \\
\sum x_i^n y_i
\end{pmatrix}
$$

donde todas las sumatorias corren desde $i = 1$ hasta $m$.

### Propiedades y consideraciones prácticas

* **Simetría y unicidad:** La matriz normal es simétrica y definida positiva siempre que existan al menos $n + 1$ valores distintos de $x_i$, garantizando solución única.
* **Caso particular $n = 1$:** Se recupera exactamente el sistema $2 \times 2$ de la aproximación lineal.
* **Caso límite $n = m - 1$:** Si todas las abscisas $x_i$ son distintas, el ajuste pasa exactamente por todos los datos ($E = 0$) y coincide con el **polinomio interpolante**.
* **Elección del grado y condicionamiento:** Aumentar $n$ siempre reduce (o mantiene) $E$, pero grados muy altos pueden sobreajustar el ruido y hacer crecer rápidamente el número de condición $\kappa(A)$ de la matriz normal (fenómeno análogo al de la matriz de Hilbert).

---

## Ejemplo desarrollado (grado $n = 2$)

Ajustar un polinomio cuadrático $P_2(x) = a_0 + a_1 x + a_2 x^2$ a los $m = 5$ datos tomados de $e^x$:

| $i$ | $x_i$ | $y_i$ | $P_2(x_i)$ | Residuo $y_i - P_2(x_i)$ | $(y_i - P_2(x_i))^2$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $0.00$ | $1.0000$ | $1.005137$ | $-0.005137$ | $2.6390 \times 10^{-5}$ |
| $2$ | $0.25$ | $1.2840$ | $1.273911$ | $+0.010089$ | $1.0178 \times 10^{-4}$ |
| $3$ | $0.50$ | $1.6487$ | $1.648143$ | $+0.000557$ | $3.1041 \times 10^{-7}$ |
| $4$ | $0.75$ | $2.1170$ | $2.127831$ | $-0.010831$ | $1.1732 \times 10^{-4}$ |
| $5$ | $1.00$ | $2.7183$ | $2.712977$ | $+0.005323$ | $2.8333 \times 10^{-5}$ |

### Sistema normal $3 \times 3$

Calculando las sumatorias de potencias $\sum x_i^p$ ($p = 0, \dots, 4$) y $\sum x_i^k y_i$ ($k = 0, 1, 2$):

$$
\begin{pmatrix}
5.0000 & 2.5000 & 1.8750 \\
2.5000 & 1.8750 & 1.5625 \\
1.8750 & 1.5625 & 1.3828125
\end{pmatrix}
\begin{pmatrix}
a_0 \\
a_1 \\
a_2
\end{pmatrix}
=
\begin{pmatrix}
8.7680000 \\
5.4514000 \\
4.4015375
\end{pmatrix}
$$

### Solución

Al resolver el sistema se obtiene:

$$
a_0 \approx 1.005137, \qquad a_1 \approx 0.864183, \qquad a_2 \approx 0.843657
$$

$$
P_2(x) = 1.005137 + 0.864183\,x + 0.843657\,x^2
$$

con error cuadrático total $E \approx 2.7413 \times 10^{-4}$ y coeficiente de determinación $R^2 \approx 0.999853$.

# Combinación Lineal de Funciones Linealmente Independientes

Tanto la aproximación lineal como la polinomial son casos particulares de una formulación mucho más general: aproximar un conjunto discreto de datos $(x_i, y_i)$ mediante una **combinación lineal de funciones base linealmente independientes** (potencias, trigonométricas, exponenciales, logarítmicas, etc.) que reflejen la física o periodicidad del problema.

---

## Planteamiento del problema

Sean $z_0(x), z_1(x), \dots, z_n(x)$ un conjunto de $n + 1$ **funciones linealmente independientes** (l.i.) y sea el conjunto de $m$ puntos experimentales $(x_i, y_i)$ con $i = 1, 2, \dots, m$ (donde $m \ge n + 1$).

Se busca la función aproximante:

$$
g(x) = a_0 z_0(x) + a_1 z_1(x) + \dots + a_n z_n(x) = \sum_{j=0}^{n} a_j z_j(x)
$$

cuyos coeficientes $a_0, a_1, \dots, a_n$ minimizan el error cuadrático total:

$$
E(a_0, a_1, \dots, a_n) = \sum_{i=1}^{m} \left[y_i - \sum_{j=0}^{n} a_j z_j(x_i)\right]^2
$$

### Notación compacta del apunte

Para simplificar el manejo de los índices, se define el valor de la $k$-ésima función base en el $i$-ésimo dato como:

$$
z_{k,i} = z_k(x_i), \qquad k \in \{0, 1, \dots, n\}, \quad i \in \{1, 2, \dots, m\}
$$

Con esta notación, el error cuadrático se escribe:

$$
E(a_0, \dots, a_n) = \sum_{i=1}^{m} \left(y_i - \sum_{j=0}^{n} a_j z_{j,i}\right)^2
$$

---

## Deducción de las ecuaciones normales

Para minimizar $E$ debemos resolver el sistema de $n + 1$ condiciones de primer orden:

$$
\frac{\partial E}{\partial a_k} = 0, \qquad k = 0, 1, \dots, n
$$

### Caso $k = 0$

Expandiendo el cuadrado y derivando término a término respecto a $a_0$:

$$
\frac{\partial E}{\partial a_0} = \sum_{i=1}^{m} \frac{\partial}{\partial a_0}\left(y_i^2 - 2 y_i \sum_{j=0}^{n} a_j z_{j,i} + \left(\sum_{j=0}^{n} a_j z_{j,i}\right)^2\right) = 0
$$

$$
-2 \sum_{i=1}^{m} y_i z_{0,i} + 2 \sum_{i=1}^{m} \left(\sum_{j=0}^{n} a_j z_{j,i}\right) z_{0,i} = 0
$$

Cancelando el factor $2$ y reagrupando las sumatorias:

$$
\sum_{j=0}^{n} a_j \sum_{i=1}^{m} z_{0,i}\,z_{j,i} = \sum_{i=1}^{m} z_{0,i}\,y_i
$$

Es decir:

$$
a_0 \sum_{i=1}^{m} z_{0,i}^2 + a_1 \sum_{i=1}^{m} z_{0,i} z_{1,i} + \dots + a_n \sum_{i=1}^{m} z_{0,i} z_{n,i} = \sum_{i=1}^{m} z_{0,i} y_i
$$

### Caso $k = 1$

Análogamente, derivando respecto a $a_1$:

$$
a_0 \sum_{i=1}^{m} z_{1,i} z_{0,i} + a_1 \sum_{i=1}^{m} z_{1,i}^2 + \dots + a_n \sum_{i=1}^{m} z_{1,i} z_{n,i} = \sum_{i=1}^{m} z_{1,i} y_i
$$

### Ecuación normal general para cualquier $k \in \{0, 1, \dots, n\}$

$$
\sum_{j=0}^{n} a_j \sum_{i=1}^{m} z_{k,i}\,z_{j,i} = \sum_{i=1}^{m} z_{k,i}\,y_i
$$

---

## Formulación matricial: $Z^T Z A = Z^T Y$

Si se organiza la evaluación de todas las funciones base sobre los $m$ puntos en la **matriz de diseño** $Z \in \mathbb{R}^{m \times (n+1)}$:

$$
Z =
\begin{bmatrix}
z_{0,1} & z_{1,1} & \cdots & z_{n,1} \\
z_{0,2} & z_{1,2} & \cdots & z_{n,2} \\
z_{0,3} & z_{1,3} & \cdots & z_{n,3} \\
\vdots & \vdots & \ddots & \vdots \\
z_{0,m} & z_{1,m} & \cdots & z_{n,m}
\end{bmatrix},
\qquad
Z^T =
\begin{bmatrix}
z_{0,1} & z_{0,2} & \cdots & z_{0,m} \\
z_{1,1} & z_{1,2} & \cdots & z_{1,m} \\
\vdots & \vdots & \ddots & \vdots \\
z_{n,1} & z_{n,2} & \cdots & z_{n,m}
\end{bmatrix}
$$

y los vectores de incógnitas $A \in \mathbb{R}^{n+1}$ y observaciones $Y \in \mathbb{R}^{m}$:

$$
A =
\begin{pmatrix}
a_0 \\
a_1 \\
\vdots \\
a_n
\end{pmatrix},
\qquad
Y =
\begin{pmatrix}
y_1 \\
y_2 \\
\vdots \\
y_m
\end{pmatrix}
$$

entonces la entrada $(k, j)$ del producto $Z^T Z$ es exactamente $\sum_{i=1}^{m} z_{k,i} z_{j,i}$ y la $k$-ésima componente de $Z^T Y$ es $\sum_{i=1}^{m} z_{k,i} y_i$. Por consiguiente, todo el sistema normal se condensa en la célebre ecuación matricial:

$$
Z^T Z\,A = Z^T Y
$$

### Observaciones clave

* **Independencia lineal en los nodos:** La matriz $Z^T Z$ es simétrica y definida positiva (e invertible) si y solo si las columnas de $Z$ son linealmente independientes, es decir, $\operatorname{rango}(Z) = n + 1$.
* **Unificación de los casos previos:** Si se eligen $z_0(x) = 1,\, z_1(x) = x,\, \dots,\, z_n(x) = x^n$, la matriz $Z$ es la matriz de Vandermonde y $Z^T Z A = Z^T Y$ reproduce exactamente el sistema normal de la aproximación polinomial discreta.
* **Flexibilidad de modelado:** Permite combinar términos periódicos ($\sin x, \cos x$), decaimientos ($e^{-x}$) y tendencias polinomiales ($1, x$) en un solo sistema lineal respecto a los parámetros $a_j$.

---

## Ejemplo desarrollado (base trigonométrica)

Ajustar $g(x) = a_0 + a_1 \sin(x) + a_2 \cos(x)$ (es decir, $z_0(x) = 1$, $z_1(x) = \sin x$, $z_2(x) = \cos x$) a los $m = 6$ puntos:

| $i$ | $x_i$ | $y_i$ | $g(x_i)$ | Residuo $y_i - g(x_i)$ | $(y_i - g(x_i))^2$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $0.0$ | $1.1$ | $1.138291$ | $-0.038291$ | $0.001466$ |
| $2$ | $1.0$ | $2.8$ | $2.699041$ | $+0.100959$ | $0.010193$ |
| $3$ | $2.0$ | $2.7$ | $2.756486$ | $-0.056486$ | $0.003191$ |
| $4$ | $3.0$ | $1.2$ | $1.257811$ | $-0.057811$ | $0.003342$ |
| $5$ | $4.0$ | $-0.3$ | $-0.419108$ | $+0.119108$ | $0.014187$ |
| $6$ | $5.0$ | $-0.8$ | $-0.732520$ | $-0.067480$ | $0.004553$ |

### Sistema normal $Z^T Z A = Z^T Y$

$$
\begin{pmatrix}
6.000000 & 0.176162 & -0.235818 \\
0.176162 & 3.047096 & 0.159208 \\
-0.235818 & 0.159208 & 2.952904
\end{pmatrix}
\begin{pmatrix}
a_0 \\
a_1 \\
a_2
\end{pmatrix}
=
\begin{pmatrix}
6.700000 \\
5.974746 \\
0.270422
\end{pmatrix}
$$

### Solución

$$
a_0 \approx 1.063939, \qquad a_1 \approx 1.895406, \qquad a_2 \approx 0.074352
$$

$$
g(x) \approx 1.063939 + 1.895406\,\sin(x) + 0.074352\,\cos(x)
$$

con error cuadrático total $E \approx 0.036932$ y coeficiente de determinación $R^2 \approx 0.996651$.

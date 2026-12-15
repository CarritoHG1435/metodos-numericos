# Integración Múltiple por Regla de Simpson 1/3 (2 y 3 Variables)

La **Regla de Simpson 1/3 compuesta** se extiende de forma natural a integrales dobles y triples aplicando integraciones iteradas (Teorema de Fubini) sobre cada dimensión con un número **par** de subintervalos. Admite tanto **dominios rectangulares/cajas** (límites constantes) como **regiones generales** con límites variables.

---

## Pesos de Simpson 1/3

Para una partición uniforme con $n$ subintervalos ($n$ par, $n \ge 2$), los pesos de Simpson 1/3 son:

$$
w_i^{(n)} =
\begin{cases}
1 & \text{si } i = 0 \text{ o } i = n \\
4 & \text{si } i \text{ es impar} \\
2 & \text{si } i \text{ es par},\; 0 < i < n
\end{cases}
$$

Para el caso simple ($n = 2$), el vector de pesos es simplemente $w^{(2)} = (1, 4, 1)$.

---

## Integrales Dobles: $\displaystyle\iint_R f(x, y)\,dy\,dx$

Sea $h_x = \dfrac{b - a}{n}$ y $x_i = a + i\,h_x$ para $i = 0, 1, \dots, n$ ($n, m$ pares).

### 1. Límites constantes $[a, b] \times [c, d]$

Con $h_y = \dfrac{d - c}{m}$ y $y_j = c + j\,h_y$:

$$
\int_a^b \int_c^d f(x, y)\,dy\,dx \approx \frac{h_x h_y}{9} \sum_{i=0}^{n} \sum_{j=0}^{m} w_i^{(n)}\,w_j^{(m)}\,f(x_i, y_j)
$$

Para la regla simple ($n = m = 2$), la matriz de pesos es $W = \begin{pmatrix} 1 & 4 & 1 \\ 4 & 16 & 4 \\ 1 & 4 & 1 \end{pmatrix}$ y el orden del error es $O(h_x^4 + h_y^4)$.

### 2. Límites variables $[a, b]$ y $c(x) \le y \le d(x)$

Para cada nodo exterior $x_i$, el paso en $y$ se adapta al intervalo local $[c(x_i), d(x_i)]$:

$$
h_{y,i} = \frac{d(x_i) - c(x_i)}{m}, \qquad y_{i,j} = c(x_i) + j\,h_{y,i}
$$

$$
\int_a^b \int_{c(x)}^{d(x)} f(x, y)\,dy\,dx \approx \frac{h_x}{3} \sum_{i=0}^{n} w_i^{(n)} \left[\frac{h_{y,i}}{3} \sum_{j=0}^{m} w_j^{(m)}\,f(x_i, y_{i,j})\right]
$$

---

## Integrales Triples: $\displaystyle\iiint_V f(x, y, z)\,dz\,dy\,dx$

Con $n, m, \ell$ pares, $h_x = \frac{b-a}{n}$ y evaluaciones anidadas:

### 1. Límites constantes $[a, b] \times [c, d] \times [r, s]$

$$
\int_a^b \int_c^d \int_r^s f(x, y, z)\,dz\,dy\,dx \approx \frac{h_x h_y h_z}{27} \sum_{i=0}^{n} \sum_{j=0}^{m} \sum_{k=0}^{\ell} w_i^{(n)} w_j^{(m)} w_k^{(\ell)}\,f(x_i, y_j, z_k)
$$

En el caso simple ($n = m = \ell = 2$) se evalúan $27$ nodos: peso $1$ en las $8$ esquinas, $4$ en las $12$ aristas, $16$ en las $6$ caras y $64$ en el centro.

### 2. Límites variables $\alpha(x, y) \le z \le \beta(x, y)$

$$
I \approx \frac{h_x}{3}\sum_{i=0}^{n} w_i^{(n)}\!\left\{\frac{h_{y,i}}{3}\sum_{j=0}^{m} w_j^{(m)}\!\left[\frac{h_{z,i,j}}{3}\sum_{k=0}^{\ell} w_k^{(\ell)}\,f(x_i, y_{i,j}, z_{i,j,k})\right]\right\}
$$

donde $h_{z,i,j} = \dfrac{\beta(x_i, y_{i,j}) - \alpha(x_i, y_{i,j})}{\ell}$ y $z_{i,j,k} = \alpha(x_i, y_{i,j}) + k\,h_{z,i,j}$. El error global es $O(h_x^4 + h_y^4 + h_z^4)$ y resulta **exacta** para polinomios de grado $\le 3$ en cada variable.

---

## Ejemplos de referencia

* **Integral doble con límite variable:**
  $$
  \int_0^1 \int_0^x (x^2 + y^2)\,dy\,dx = \int_0^1 \frac{4}{3} x^3\,dx = \frac{1}{3} \approx 0.3333333333
  $$
* **Integral triple sobre una caja:**
  $$
  \int_0^1 \int_0^2 \int_0^1 (xy + z^2)\,dz\,dy\,dx = \frac{5}{3} \approx 1.6666666667
  $$

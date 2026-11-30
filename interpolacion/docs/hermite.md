# Polinomio Interpolante de Hermite

Los **polinomios de Hermite** permiten construir un polinomio interpolante $H_{2n+1}(x)$ en los $n + 1$ nodos $(x_0, f_0), (x_1, f_1), \dots, (x_n, f_n)$ que no solo coincide con los valores de la función, sino también con sus **primeras derivadas** en cada nodo:

$$
H_{2n+1}(x_i) = f(x_i) \qquad \text{y} \qquad H'_{2n+1}(x_i) = f'(x_i) \qquad \forall i \in \{0, 1, \dots, n\}
$$

Como se imponen $2(n + 1)$ condiciones, el polinomio de Hermite será de grado a lo sumo $2n + 1$.

---

## Teorema de Hermite

Sea $f \in C^1_{[a, b]}$ y sean $x_0, x_1, \dots, x_n \in [a, b]$ nodos distintos. El polinomio de menor grado que concuerda con $f$ y $f'$ en cada $x_i$ es:

$$
H_{2n+1}(x) = \sum_{j = 0}^{n} f(x_j)\,H_{n, j}(x) + \sum_{j = 0}^{n} f'(x_j)\,\hat{H}_{n, j}(x)
$$

donde los polinomios base se definen a partir de los polinomios de Lagrange $L_{n, j}(x) = \prod_{\substack{k=0 \\ k \neq j}}^{n} \frac{x - x_k}{x_j - x_k}$ como:

$$
H_{n, j}(x) = \bigl[1 - 2(x - x_j)\,L'_{n, j}(x_j)\bigr]\,L_{n, j}^2(x)
$$

$$
\hat{H}_{n, j}(x) = (x - x_j)\,L_{n, j}^2(x)
$$

*(Recordando que $L_{n, j}(x_j) = 1$ y $L_{n, j}(x_i) = 0$ si $i \neq j$.)*

---

## Demostración de las condiciones de interpolación

### 1. Coincidencia en la función: $H_{2n+1}(x_i) = f(x_i)$

Evaluando $H_{n, j}(x)$ y $\hat{H}_{n, j}(x)$ en cualquier nodo $x_i$:

* Para $H_{n, j}(x_i)$:
  * Si $i \neq j$: como $L_{n, j}(x_i) = 0$, resulta $H_{n, j}(x_i) = \bigl[1 - 2(x_i - x_j)L'_{n, j}(x_j)\bigr] L_{n, j}^2(x_i) = 0$.
  * Si $i = j$: $H_{n, j}(x_j) = \bigl[1 - 2(x_j - x_j)L'_{n, j}(x_j)\bigr] L_{n, j}^2(x_j) = 1 \cdot 1^2 = 1$.

* Para $\hat{H}_{n, j}(x_i)$:
  * Si $i \neq j$: $L_{n, j}(x_i) = 0 \implies \hat{H}_{n, j}(x_i) = 0$.
  * Si $i = j$: $x_j - x_j = 0 \implies \hat{H}_{n, j}(x_j) = 0$.

Por lo tanto:

$$
H_{2n+1}(x_i) = \sum_{\substack{j=0 \\ j \neq i}}^{n} f(x_j)(0) + f(x_i)(1) + \sum_{j=0}^{n} f'(x_j)(0) = f(x_i)
$$

### 2. Coincidencia en la derivada: $H'_{2n+1}(x_i) = f'(x_i)$

Derivando $H_{n, j}(x)$ respecto a $x$:

$$
H'_{n, j}(x) = \bigl[1 - 2(x - x_j)L'_{n, j}(x_j)\bigr] \cdot 2 L_{n, j}(x) L'_{n, j}(x) - 2 L'_{n, j}(x_j) L_{n, j}^2(x)
$$

* Si $i = j$: $H'_{n, j}(x_j) = 2 L'_{n, j}(x_j) - 2 L'_{n, j}(x_j) = 0$.
* Si $i \neq j$: cada término contiene $L_{n, j}(x_i) = 0$, luego $H'_{n, j}(x_i) = 0$.

Derivando $\hat{H}_{n, j}(x)$ respecto a $x$:

$$
\hat{H}'_{n, j}(x) = L_{n, j}^2(x) + 2(x - x_j) L_{n, j}(x) L'_{n, j}(x)
$$

* Si $i = j$: $\hat{H}'_{n, j}(x_j) = L_{n, j}^2(x_j) + 0 = 1$.
* Si $i \neq j$: $\hat{H}'_{n, j}(x_i) = 0 + 0 = 0$.

Por lo tanto:

$$
H'_{2n+1}(x_i) = \sum_{\substack{j=0 \\ j \neq i}}^{n} f(x_j)(0) + f(x_i)(0) + \sum_{\substack{j=0 \\ j \neq i}}^{n} f'(x_j)(0) + f'(x_i)(1) = f'(x_i)
$$

---

## Ejemplo ilustrativo

Para $f(x) = x^3$ con $2$ nodos ($n = 1$): $x_0 = 0$ y $x_1 = 1$:

* $f(0) = 0$, $f'(0) = 0$
* $f(1) = 1$, $f'(1) = 3$

Con $L_{1,0}(x) = 1 - x$ ($L'_{1,0} = -1$) y $L_{1,1}(x) = x$ ($L'_{1,1} = 1$):

* $H_{1,0}(x) = (1 + 2x)(1 - x)^2$, $\quad \hat{H}_{1,0}(x) = x(1 - x)^2$
* $H_{1,1}(x) = (1 - 2(x - 1))x^2 = (3 - 2x)x^2$, $\quad \hat{H}_{1,1}(x) = (x - 1)x^2$

Sustituyendo en $H_3(x)$:

$$
H_3(x) = 0\cdot H_{1,0}(x) + 1\cdot(3 - 2x)x^2 + 0\cdot\hat{H}_{1,0}(x) + 3\cdot(x - 1)x^2 = 3x^2 - 2x^3 + 3x^3 - 3x^2 = x^3
$$

El polinomio de grado $2(1) + 1 = 3$ reproduce exactamente $f(x) = x^3$.

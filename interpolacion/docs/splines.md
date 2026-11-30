# Splines Cúbicos

Cuando el número de nodos $x_0, x_1, \dots, x_n$ es grande, construir un único polinomio interpolante global (como Lagrange o Hermite) produce grados muy altos y fuertes oscilaciones entre los nodos. Para evitarlo se realiza una **interpolación segmentada**.

Unir los puntos con segmentos de recta genera picos (esquinas donde no existe derivada) en las uniones. El método más común para lograr una curva suave es utilizar **polinomios cúbicos por tramos** (*splines cúbicos*).

---

## Definición y condiciones

Si $f$ está definida en $[a, b]$ con $a = x_0 < x_1 < x_2 < \dots < x_n = b$, se define el spline cúbico en cada subintervalo $[x_j, x_{j+1}]$ ($j = 0, \dots, n - 1$) como el polinomio cúbico:

$$
S_j(x) = a_j + b_j(x - x_j) + c_j(x - x_j)^2 + d_j(x - x_j)^3
$$

Para garantizar que la curva interpole los datos y sea suave ($C^2$) en todo $[a, b]$, se deben cumplir las siguientes condiciones:

* **a)** $S_j(x_j) = f_j$ para $j = 0, \dots, n - 1$ *(luego $a_j = f_j$)*
* **b)** $S_j(x_{j+1}) = f_{j+1}$ para $j = 0, \dots, n - 1$
* **c)** $S_{j+1}(x_{j+1}) = f_{j+1}$ *(continuidad de los tramos en cada nodo interior)*
* **d)** $S'_j(x_{j+1}) = S'_{j+1}(x_{j+1})$ para $j = 0, \dots, n - 2$ *(continuidad de la primera derivada)*
* **e)** $S''_j(x_{j+1}) = S''_{j+1}(x_{j+1})$ para $j = 0, \dots, n - 2$ *(continuidad de la segunda derivada)*
* **f) Condiciones de frontera** (se elige una de las dos):
  * **Spline natural (frontera libre):** $S''(x_0) = S''(x_n) = 0$
  * **Spline sujeto (frontera condicionada):** $S'(x_0) = f'(x_0)$ y $S'(x_n) = f'(x_n)$

---

## Sistema tridiagonal para los coeficientes

Definiendo $h_j = x_{j+1} - x_j$, al aplicar las condiciones de continuidad se obtiene el sistema lineal tridiagonal para $c_0, c_1, \dots, c_n$:

* En las ecuaciones interiores ($i = 1, \dots, n - 1$):
  $$
  h_{i-1} c_{i-1} + 2(h_{i-1} + h_i) c_i + h_i c_{i+1} = \frac{3}{h_i}(a_{i+1} - a_i) - \frac{3}{h_{i-1}}(a_i - a_{i-1})
  $$
* Para **spline natural**: $c_0 = 0$ y $c_n = 0$.
* Para **spline sujeto**:
  $$
  2h_0 c_0 + h_0 c_1 = \frac{3}{h_0}(a_1 - a_0) - 3f'(x_0), \qquad h_{n-1} c_{n-1} + 2h_{n-1} c_n = 3f'(x_n) - \frac{3}{h_{n-1}}(a_n - a_{n-1})
  $$

Una vez calculados los valores $c_j$, se obtienen directamente $b_j$ y $d_j$ en cada tramo $j = 0, \dots, n - 1$:

$$
b_j = \frac{a_{j+1} - a_j}{h_j} - \frac{h_j}{3}(2c_j + c_{j+1}), \qquad d_j = \frac{c_{j+1} - c_j}{3h_j}
$$

---

## Ejemplo desarrollado

Obtener el spline cúbico natural en los puntos $(1, 2)$, $(2, 3)$ y $(3, 5)$.

Se plantean los dos tramos:
* $S_0(x) = a_0 + b_0(x - 1) + c_0(x - 1)^2 + d_0(x - 1)^3$ en $[1, 2]$
* $S_1(x) = a_1 + b_1(x - 2) + c_1(x - 2)^2 + d_1(x - 2)^3$ en $[2, 3]$

Con $h_0 = 2 - 1 = 1$, $h_1 = 3 - 2 = 1$, $a_0 = 2$, $a_1 = 3$ y $f_2 = 5$:

1. Frontera natural: $S''_0(1) = 2c_0 = 0 \implies c_0 = 0$, y $S''_1(3) = 2c_1 + 6d_1 = 0 \implies c_2 = 0$.
2. Ecuación en el nodo interior $x_1 = 2$:
   $$
   1 \cdot c_0 + 2(1 + 1)c_1 + 1 \cdot c_2 = \frac{3}{1}(5 - 3) - \frac{3}{1}(3 - 2) \implies 4c_1 = 3 \implies c_1 = \frac{3}{4}
   $$
3. Coeficientes restantes:
   * Tramo $S_0$: $b_0 = \frac{3 - 2}{1} - \frac{1}{3}\bigl(0 + \frac{3}{4}\bigr) = \frac{3}{4}$, $\quad d_0 = \frac{3/4 - 0}{3} = \frac{1}{4}$
   * Tramo $S_1$: $b_1 = \frac{5 - 3}{1} - \frac{1}{3}\bigl(2\cdot\frac{3}{4} + 0\bigr) = \frac{3}{2}$, $\quad d_1 = \frac{0 - 3/4}{3} = -\frac{1}{4}$

Por lo tanto:

$$
S(x) = \begin{cases}
2 + \dfrac{3}{4}(x - 1) + \dfrac{1}{4}(x - 1)^3, & x \in [1, 2] \\[8pt]
3 + \dfrac{3}{2}(x - 2) + \dfrac{3}{4}(x - 2)^2 - \dfrac{1}{4}(x - 2)^3, & x \in [2, 3]
\end{cases}
$$

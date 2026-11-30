# Fórmula de Derivación de 3 Puntos

Consideremos tres puntos igualmente espaciados $(x_0, f_0)$, $(x_1, f_1)$ y $(x_2, f_2)$ con $x_1 = x_0 + h$, $x_2 = x_0 + 2h$ ($h > 0$) para una función $f \in C^3[a, b]$.

---

## Deducción desde el polinomio de Lagrange $P_2(x)$

El polinomio interpolante de Lagrange de grado $2$ (parábola) que pasa por los tres nodos es:

$$
P_2(x) = \frac{(x - x_1)(x - x_2)}{(-h)(-2h)}\,f_0
+ \frac{(x - x_0)(x - x_2)}{(h)(-h)}\,f_1
+ \frac{(x - x_0)(x - x_1)}{(2h)(h)}\,f_2
$$

Simplificando los denominadores:

$$
P_2(x) = \frac{(x - x_1)(x - x_2)}{2h^2}\,f_0
- \frac{(x - x_0)(x - x_2)}{h^2}\,f_1
+ \frac{(x - x_0)(x - x_1)}{2h^2}\,f_2
$$

Derivando $P_2(x)$ respecto a $x$:

$$
P_2'(x) = \frac{f_0}{2h^2}\bigl[(x - x_1) + (x - x_2)\bigr]
- \frac{f_1}{h^2}\bigl[(x - x_0) + (x - x_2)\bigr]
+ \frac{f_2}{2h^2}\bigl[(x - x_0) + (x - x_1)\bigr]
$$

Evaluando $P_2'(x)$ en cada uno de los tres nodos $x_0$, $x_1$ y $x_2$ se obtienen las tres fórmulas de orden $O(h^2)$.

---

## Fórmulas resultantes y términos de error

El término de error de la interpolación es:

$$
f(x) = P_2(x) + \frac{(x - x_0)(x - x_1)(x - x_2)}{3!}\,f'''\bigl(\xi(x)\bigr)
$$

Al derivar y evaluar en un nodo $x_k \in \{x_0, x_1, x_2\}$, el término que contiene $(x - x_0)(x - x_1)(x - x_2)$ se anula, quedando únicamente:

$$
E(x_k) = \frac{1}{6}\,f'''(\xi)\,\left.\frac{d}{dx}\bigl[(x - x_0)(x - x_1)(x - x_2)\bigr]\right|_{x=x_k}
$$

### 1. Extremo izquierdo (progresiva en $x_0$)

$$
f'(x_0) \approx P_2'(x_0) = \frac{1}{2h}\bigl[-3f_0 + 4f_1 - f_2\bigr], \qquad E(x_0) = \frac{h^2}{3}\,f'''(\xi)
$$

### 2. Punto medio (centrada en $x_1$) — *mayor precisión*

$$
f'(x_1) \approx P_2'(x_1) = \frac{1}{2h}\bigl[-f_0 + f_2\bigr], \qquad E(x_1) = -\frac{h^2}{6}\,f'''(\xi)
$$

> Nótese que la magnitud del error en la fórmula centrada es **la mitad** que en las fórmulas de extremo, por lo que siempre se prefiere en nodos interiores de una tabla.

### 3. Extremo derecho (regresiva en $x_2$)

$$
f'(x_2) \approx P_2'(x_2) = \frac{1}{2h}\bigl[f_0 - 4f_1 + 3f_2\bigr], \qquad E(x_2) = \frac{h^2}{3}\,f'''(\xi)
$$

---

## Ejemplo desarrollado

Sea $f(x) = \dfrac{x^2 \sin(x + 3)}{1 + e^{3x}}$ tabulada con $h = 0.2$ en $x = 1.0, 1.2, 1.4, 1.6, 1.8, 2.0$.

Para obtener la mejor aproximación en cada nodo de la tabla:
* En el extremo izquierdo $x_0 = 1.0$ se aplica la fórmula de **extremo izquierdo** con $\{1.0, 1.2, 1.4\}$.
* En los nodos interiores $x_1 = 1.2, x_2 = 1.4, x_3 = 1.6, x_4 = 1.8$ se aplica la fórmula **centrada** usando $\{x_{i-1}, x_i, x_{i+1}\}$.
* En el extremo derecho $x_5 = 2.0$ se aplica la fórmula de **extremo derecho** con $\{1.6, 1.8, 2.0\}$.

En cada punto, el valor obtenido coincide exactamente con la pendiente de la recta tangente a la parábola de Lagrange $P_2(x)$ que pasa por los tres nodos seleccionados.

# Fórmula de Derivación de 5 Puntos

Consideremos cinco puntos igualmente espaciados $(x_0, f_0), (x_1, f_1), (x_2, f_2), (x_3, f_3), (x_4, f_4)$ con $x_i = x_0 + i h$ ($h > 0$) para una función $f \in C^5[a, b]$.

---

## Deducción desde el polinomio de Lagrange $P_4(x)$

El polinomio interpolante de Lagrange de grado $4$ que pasa por los cinco nodos es:

$$
\begin{aligned}
P_4(x) &= \frac{f_0}{24h^4}\prod_{i \neq 0}(x - x_i)
- \frac{f_1}{6h^4}\prod_{i \neq 1}(x - x_i)
+ \frac{f_2}{4h^4}\prod_{i \neq 2}(x - x_i) \\
&\quad - \frac{f_3}{6h^4}\prod_{i \neq 3}(x - x_i)
+ \frac{f_4}{24h^4}\prod_{i \neq 4}(x - x_i)
\end{aligned}
$$

Al derivar $P_4(x)$ respecto a $x$ mediante la regla del producto y evaluar $P_4'(x_k)$ en cada uno de los cinco nodos $x_0, x_1, x_2, x_3, x_4$, se obtienen cinco fórmulas cerradas de orden $O(h^4)$.

---

## Fórmulas resultantes y términos de error

De la cota de error de interpolación de Lagrange:

$$
f(x) = P_4(x) + \frac{\prod_{j=0}^{4}(x - x_j)}{5!}\,f^{(5)}\bigl(\xi(x)\bigr)
$$

Al derivar y evaluar en cada nodo $x_k$:

$$
E(x_k) = \frac{1}{120}\left(\prod_{\substack{j=0 \\ j \neq k}}^{4}(x_k - x_j)\right)f^{(5)}(\xi)
$$

### 1. Extremo izquierdo (en $x_0$)

$$
f'(x_0) \approx P_4'(x_0) = \frac{1}{12h}\bigl[-25f_0 + 48f_1 - 36f_2 + 16f_3 - 3f_4\bigr], \qquad E(x_0) = \frac{h^4}{5}\,f^{(5)}(\xi)
$$

### 2. Interior izquierdo (en $x_1$)

$$
f'(x_1) \approx P_4'(x_1) = \frac{1}{12h}\bigl[-3f_0 - 10f_1 + 18f_2 - 6f_3 + f_4\bigr], \qquad E(x_1) = -\frac{h^4}{20}\,f^{(5)}(\xi)
$$

### 3. Punto medio (centrada en $x_2$) — *mayor precisión*

$$
f'(x_2) \approx P_4'(x_2) = \frac{1}{12h}\bigl[f_0 - 8f_1 + 8f_3 - f_4\bigr], \qquad E(x_2) = \frac{h^4}{30}\,f^{(5)}(\xi)
$$

> La fórmula centrada en $x_2$ no depende de $f_2$ y tiene la menor constante de error ($\frac{1}{30}$ frente a $\frac{1}{20}$ en nodos adyacentes y $\frac{1}{5}$ en los extremos).

### 4. Interior derecho (en $x_3$)

$$
f'(x_3) \approx P_4'(x_3) = \frac{1}{12h}\bigl[-f_0 + 6f_1 - 18f_2 + 10f_3 + 3f_4\bigr], \qquad E(x_3) = -\frac{h^4}{20}\,f^{(5)}(\xi)
$$

### 5. Extremo derecho (en $x_4$)

$$
f'(x_4) \approx P_4'(x_4) = \frac{1}{12h}\bigl[3f_0 - 16f_1 + 36f_2 - 48f_3 + 25f_4\bigr], \qquad E(x_4) = \frac{h^4}{5}\,f^{(5)}(\xi)
$$

---

## Aplicación sobre una tabla de $m \ge 5$ puntos

Para obtener la mejor aproximación $O(h^4)$ en cada nodo de una tabla $x_0, x_1, \dots, x_{m-1}$:
* En $i = 0$ se usa la fórmula de **extremo izquierdo** sobre $\{x_0, \dots, x_4\}$.
* En $i = 1$ se usa la fórmula de **interior izquierdo** sobre $\{x_0, \dots, x_4\}$.
* En los nodos centrales $2 \le i \le m - 3$ se usa la fórmula **centrada** sobre $\{x_{i-2}, x_{i-1}, x_i, x_{i+1}, x_{i+2}\}$.
* En $i = m - 2$ se usa la fórmula de **interior derecho** sobre $\{x_{m-5}, \dots, x_{m-1}\}$.
* En $i = m - 1$ se usa la fórmula de **extremo derecho** sobre $\{x_{m-5}, \dots, x_{m-1}\}$.

# Interpolación Polinomial de Lagrange

El problema de la interpolación consiste en obtener el polinomio de menor grado, $P(x)$, para el cual, dados los $n + 1$ puntos $(x_0, y_0), (x_1, y_1), \dots, (x_n, y_n)$ con abscisas distintas entre sí, se cumpla:

$$
P(x_i) = y_i \qquad \text{para } i \in \{0, 1, \dots, n\}
$$

El grado del polinomio $P(x)$ es a lo sumo $n$:
* Para $1$ punto $(x_0, y_0)$ se obtiene una constante: $P(x) = a_0$.
* Para $2$ puntos $(x_0, y_0), (x_1, y_1)$ se obtiene una recta: $P(x) = a_1 x + a_0$.

---

## Polinomios base de Lagrange

Dados los $n + 1$ puntos $(x_0, y_0), (x_1, y_1), \dots, (x_n, y_n)$, se definen los polinomios de Lagrange de grado $n$ como:

$$
L_{n, 0}(x) = \frac{(x - x_1)(x - x_2)\cdots(x - x_n)}{(x_0 - x_1)(x_0 - x_2)\cdots(x_0 - x_n)}
$$

$$
L_{n, 1}(x) = \frac{(x - x_0)(x - x_2)\cdots(x - x_n)}{(x_1 - x_0)(x_1 - x_2)\cdots(x_1 - x_n)}
$$

En general, para cualquier $i \in \{0, 1, \dots, n\}$:

$$
L_{n, i}(x) = \frac{(x - x_0)\cdots(x - x_{i-1})(x - x_{i+1})\cdots(x - x_n)}{(x_i - x_0)\cdots(x_i - x_{i-1})(x_i - x_{i+1})\cdots(x_i - x_n)} = \prod_{\substack{j = 0 \\ j \neq i}}^{n} \frac{x - x_j}{x_i - x_j}
$$

### Propiedad fundamental

Notemos que al evaluar $L_{n, i}$ en cada nodo $x_j$ se cumple:

$$
L_{n, i}(x_j) = \begin{cases} 1 & \text{si } i = j \\ 0 & \text{si } i \neq j \end{cases}
$$

Por lo tanto, el polinomio interpolante en $(x_0, y_0), (x_1, y_1), \dots, (x_n, y_n)$ es:

$$
P_n(x) = L_{n, 0}(x)y_0 + L_{n, 1}(x)y_1 + \dots + L_{n, n}(x)y_n = \sum_{i = 0}^{n} L_{n, i}(x)\,y_i
$$

ya que al evaluar en cualquier nodo $x_i$ todos los términos excepto el $i$-ésimo se anulan y resulta $P_n(x_i) = y_i$.

---

## Término del error

Si $P_n(x)$ es el polinomio interpolante en $(x_0, f_0), (x_1, f_1), \dots, (x_n, f_n)$ para una función $f(x)$ con $(n + 1)$ derivadas continuas en $[x_0, x_n]$, entonces:

$$
f(x) = P_n(x) + \text{Error} = P_n(x) + \frac{(x - x_0)(x - x_1)\cdots(x - x_n)}{(n + 1)!}\, f^{(n+1)}\bigl(\xi(x)\bigr)
$$

con $\xi(x) \in [x_0, x_n]$.

---

## Ejemplo desarrollado

Obtenga el polinomio interpolante de Lagrange en los puntos $(-1, 3)$, $(1, -2)$, $(2, 4)$ y $(3, 2)$.

Aquí $n = 3$ ($4$ puntos):

$$
P_3(x) = L_{3, 0}(x)y_0 + L_{3, 1}(x)y_1 + L_{3, 2}(x)y_2 + L_{3, 3}(x)y_3
$$

Sustituyendo cada nodo y ordenada:

$$
\begin{aligned}
P_3(x) &= 3\frac{(x - 1)(x - 2)(x - 3)}{(-1 - 1)(-1 - 2)(-1 - 3)}
- 2\frac{(x + 1)(x - 2)(x - 3)}{(1 + 1)(1 - 2)(1 - 3)}
+ 4\frac{(x + 1)(x - 1)(x - 3)}{(2 + 1)(2 - 1)(2 - 3)}
+ 2\frac{(x + 1)(x - 1)(x - 2)}{(3 + 1)(3 - 1)(3 - 2)} \\[6pt]
&= -\frac{1}{8}(x - 1)(x - 2)(x - 3)
- \frac{1}{2}(x + 1)(x - 2)(x - 3)
- \frac{4}{3}(x + 1)(x - 1)(x - 3)
+ \frac{1}{4}(x + 1)(x - 1)(x - 2)
\end{aligned}
$$

Simplificando los términos semejantes se obtiene el polinomio cúbico:

$$
P_3(x) = -\frac{41}{24}x^3 + \frac{25}{4}x^2 - \frac{19}{24}x - \frac{23}{4}
$$

*(Verificación: $P_3(-1) = 3$, $P_3(1) = -2$, $P_3(2) = 4$, $P_3(3) = 2$.)*

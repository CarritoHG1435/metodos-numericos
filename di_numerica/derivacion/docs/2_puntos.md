# Fórmula de Derivación de 2 Puntos

Sean $(x_0, f_0)$ y $(x_1, f_1)$ dos puntos igualmente espaciados de una función $f \in C^2[a, b]$, con $x_1 = x_0 + h$ y $h > 0$. La idea de la derivación numérica consiste en construir el **polinomio interpolante de Lagrange** que pasa por los nodos y usar su derivada como aproximación de $f'(x)$.

---

## Deducción desde el polinomio de Lagrange $P_1(x)$

El polinomio interpolante de Lagrange de grado $1$ (la recta secante) que pasa por $(x_0, f_0)$ y $(x_1, f_1)$ es:

$$
P_1(x) = \frac{x - x_1}{x_0 - x_1}\,f_0 + \frac{x - x_0}{x_1 - x_0}\,f_1 = \frac{x_1 - x}{h}\,f_0 + \frac{x - x_0}{h}\,f_1
$$

Con el término de error de la interpolación de Lagrange:

$$
f(x) = P_1(x) + \frac{(x - x_0)(x - x_1)}{2!}\,f''\bigl(\xi(x)\bigr), \qquad \xi(x) \in (x_0, x_1)
$$

Derivando respecto a $x$:

$$
P_1'(x) = \frac{f_1 - f_0}{h}
$$

y al evaluar la derivada del término de error en $x_0$ o en $x_1$ se obtienen las dos variantes clásicas de orden $O(h)$:

---

## Variantes y términos de error

### 1. Diferencia progresiva (hacia adelante)

Usa los nodos $x_0$ y $x_1 = x_0 + h$:

$$
f'(x_0) \approx P_1'(x_0) = \frac{f(x_0 + h) - f(x_0)}{h}
$$

Con error de truncamiento:

$$
E(x_0) = -\frac{h}{2}\,f''(\xi), \qquad \xi \in (x_0, x_0 + h)
$$

### 2. Diferencia regresiva (hacia atrás)

Usa los nodos $x_{-1} = x_0 - h$ y $x_0$:

$$
f'(x_0) \approx P_1'(x_0) = \frac{f(x_0) - f(x_0 - h)}{h}
$$

Con error de truncamiento:

$$
E(x_0) = \frac{h}{2}\,f''(\xi), \qquad \xi \in (x_0 - h, x_0)
$$

> **Interpretación geométrica:** $P_1(x)$ es la recta secante que une los dos nodos, por lo que su pendiente constante $P_1'(x)$ aproxima la pendiente de la recta tangente a $f(x)$ en $x_0$.

---

## Relación con la serie de Taylor

Desarrollando $f(x_0 + h)$ alrededor de $x_0$:

$$
f(x_0 + h) = f(x_0) + h\,f'(x_0) + \frac{h^2}{2}\,f''(\xi)
$$

Despejando $f'(x_0)$:

$$
f'(x_0) = \frac{f(x_0 + h) - f(x_0)}{h} - \frac{h}{2}\,f''(\xi)
$$

lo que confirma que el error disminuye linealmente con $h$ (orden $O(h)$).

---

## Ejemplo desarrollado

Aproximar $f'(0.5)$ para $f(x) = \sin(x)$ con $h = 0.2$ mediante la fórmula progresiva.

* Nodos: $x_0 = 0.5$, $x_1 = 0.7$.
* Valores: $f_0 = \sin(0.5) \approx 0.479426$, $f_1 = \sin(0.7) \approx 0.644218$.
* Polinomio interpolante de Lagrange:
  $$
  P_1(x) = \frac{0.7 - x}{0.2}(0.479426) + \frac{x - 0.5}{0.2}(0.644218) \approx 0.823961\,x + 0.067445
  $$
* Derivada aproximada:
  $$
  f'(0.5) \approx P_1'(0.5) = \frac{0.644218 - 0.479426}{0.2} \approx 0.823961
  $$
* Valor exacto: $\cos(0.5) \approx 0.877583$ (error absoluto $\approx 0.053622$).

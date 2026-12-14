# Regla de Simpson 3/8 (Simple y Compuesta)

La **regla de Simpson 3/8** aproxima $\int_a^b f(x)\,dx$ integrando un **polinomio interpolante de Lagrange de grado 3** (cúbico) que pasa por **4 puntos** igualmente espaciados.

---

## 1. Regla de Simpson 3/8 Simple ($n = 3$)

Consideremos cuatro nodos igualmente espaciados $x_0 = a$, $x_1 = x_0 + h$, $x_2 = x_0 + 2h$, $x_3 = x_0 + 3h = b$, con $h = \dfrac{b - a}{3}$.

El polinomio interpolante de Lagrange de grado $3$ es:

$$
\begin{aligned}
P_3(x) &= -\frac{f_0}{6h^3}(x - x_1)(x - x_2)(x - x_3)
+ \frac{f_1}{2h^3}(x - x_0)(x - x_2)(x - x_3) \\
&\quad - \frac{f_2}{2h^3}(x - x_0)(x - x_1)(x - x_3)
+ \frac{f_3}{6h^3}(x - x_0)(x - x_1)(x - x_2)
\end{aligned}
$$

Integrando $P_3(x)$ en $[x_0, x_3]$ se obtiene:

$$
\int_{x_0}^{x_3} f(x)\,dx \approx \int_{x_0}^{x_3} P_3(x)\,dx = \frac{3}{8}h\bigl[f_0 + 3f_1 + 3f_2 + f_3\bigr]
$$

Con término de error:

$$
E = -\frac{3h^5}{80}\,f^{(4)}(\xi), \qquad \xi \in (x_0, x_3)
$$

---

## 2. Regla de Simpson 3/8 Compuesta ($n = 3k$, múltiplo de 3)

Se particiona $[a, b] = [x_0, x_n]$ en $n = 3k$ subintervalos iguales ($k \in \mathbb{N}$, es decir, $n$ debe ser **múltiplo de 3**), con:

$$
h = \frac{b - a}{n}, \qquad x_i = x_0 + i h \quad (i = 0, 1, \dots, n)
$$

Agrupando los nodos en $k$ bloques cúbicos consecutivos $S_0, S_3, S_6, \dots, S_{3(k-1)}$:

$$
\begin{aligned}
\int_{x_0}^{x_n} f(x)\,dx
&\approx S_0 + S_3 + S_6 + \cdots + S_{3(k-1)} \\[6pt]
&= \frac{3}{8}h\Bigl[(f_0 + 3f_1 + 3f_2 + f_3) + (f_3 + 3f_4 + 3f_5 + f_6) + \cdots + (f_{3k-3} + 3f_{3k-2} + 3f_{3k-1} + f_{3k})\Bigr] \\[6pt]
&= \frac{3}{8}h\left[f_0 + 3\sum_{j=1}^{k}\bigl(f_{3j-2} + f_{3j-1}\bigr) + 2\sum_{j=1}^{k-1} f_{3j} + f_n\right]
\end{aligned}
$$

### Error de truncamiento (compuesta)

$$
E = -\frac{b - a}{80}\,h^4\,f^{(4)}(\xi) = -\frac{(b - a)^5}{80n^4}\,f^{(4)}(\xi), \qquad \xi \in (a, b)
$$

El patrón de pesos sobre los nodos es **$1, 3, 3, 2, 3, 3, 2, \dots, 3, 3, 1$**, el orden de convergencia es $O(h^4)$ y el método es exacto para cualquier polinomio de grado $\le 3$.

---

## Ejemplo

Aproximar $\int_0^{\pi} \sin(x)\,dx = 2$:
* **Simple ($n = 3$, $h = \pi/3$):** $\frac{3\pi}{24}\bigl[0 + 3\tfrac{\sqrt{3}}{2} + 3\tfrac{\sqrt{3}}{2} + 0\bigr] = \frac{3\sqrt{3}\pi}{8} \approx 2.040524$.
* **Compuesta ($n = 6$, $h = \pi/6$):** $2$ bloques cúbicos de Lagrange dan $\approx 2.002010$ (error absoluto $\approx 2.01 \times 10^{-3}$).

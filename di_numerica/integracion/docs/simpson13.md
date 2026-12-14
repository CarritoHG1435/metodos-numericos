# Regla de Simpson 1/3 (Simple y Compuesta)

La **regla de Simpson 1/3** aproxima $\int_a^b f(x)\,dx$ integrando un **polinomio interpolante de Lagrange de grado 2** (parábola) que pasa por **3 puntos** igualmente espaciados.

---

## 1. Regla de Simpson 1/3 Simple ($n = 2$)

Consideremos tres nodos igualmente espaciados $x_0 = a$, $x_1 = x_0 + h$, $x_2 = x_0 + 2h = b$, con $h = \dfrac{b - a}{2}$.

El polinomio interpolante de Lagrange de grado $2$ es:

$$
P_2(x) = \frac{f_0}{2h^2}(x - x_1)(x - x_2) - \frac{f_1}{h^2}(x - x_0)(x - x_2) + \frac{f_2}{2h^2}(x - x_0)(x - x_1)
$$

Integrando término a término desde $x_0$ hasta $x_2$:

$$
\begin{aligned}
\int_{x_0}^{x_2} P_2(x)\,dx
&= \frac{f_0}{2h^2}\int_{x_0}^{x_2}\bigl[(x - x_1)^2 - h(x - x_1)\bigr]\,dx
- \frac{f_1}{h^2}\int_{x_0}^{x_2}\bigl[(x - x_0)^2 - 2h(x - x_0)\bigr]\,dx \\
&\quad + \frac{f_2}{2h^2}\int_{x_0}^{x_2}\bigl[(x - x_0)^2 - h(x - x_0)\bigr]\,dx \\[6pt]
&= \frac{h}{3}f_0 + \frac{4h}{3}f_1 + \frac{h}{3}f_2 = \frac{h}{3}\bigl[f_0 + 4f_1 + f_2\bigr]
\end{aligned}
$$

Por lo tanto:

$$
\int_{x_0}^{x_2} f(x)\,dx \approx \frac{h}{3}\bigl[f_0 + 4f_1 + f_2\bigr], \qquad E = -\frac{h^5}{90}\,f^{(4)}(\xi), \quad \xi \in (x_0, x_2)
$$

> Aunque $P_2(x)$ es de grado $2$, por simetría el término cúbico del error se cancela y la regla de Simpson 1/3 resulta **exacta para polinomios hasta grado 3**.

---

## 2. Regla de Simpson 1/3 Compuesta ($n = 2k$, $n$ par)

Se particiona $[a, b] = [x_0, x_n]$ en un número **par** de subintervalos iguales $n = 2k$ ($k \ge 1$), con:

$$
h = \frac{b - a}{n}, \qquad x_i = x_0 + i h \quad (i = 0, 1, \dots, n)
$$

Agrupando los nodos en $k$ bloques parabólicos consecutivos $S_0, S_2, S_4, \dots, S_{2k-2}$:

$$
\begin{aligned}
\int_{x_0}^{x_n} f(x)\,dx
&\approx \sum_{i=0}^{k-1} S_{2i} = S_0 + S_2 + S_4 + \cdots + S_{2k-2} \\[6pt]
&= \frac{h}{3}\bigl[(f_0 + 4f_1 + f_2) + (f_2 + 4f_3 + f_4) + \cdots + (f_{2k-2} + 4f_{2k-1} + f_{2k})\bigr] \\[6pt]
&= \frac{h}{3}\left[f_0 + 2\sum_{j=1}^{k-1} f_{2j} + 4\sum_{j=1}^{k} f_{2j-1} + f_n\right]
\end{aligned}
$$

### Error de truncamiento (compuesta)

$$
E = -\frac{b - a}{180}\,h^4\,f^{(4)}(\xi) = -\frac{(b - a)^5}{180n^4}\,f^{(4)}(\xi), \qquad \xi \in (a, b)
$$

El patrón de pesos sobre los nodos es **$1, 4, 2, 4, 2, \dots, 4, 1$** y el orden de convergencia es $O(h^4)$.

---

## Ejemplo

Aproximar $\int_0^{\pi} \sin(x)\,dx = 2$:
* **Simple ($n = 2$, $h = \pi/2$):** $\frac{\pi}{6}\bigl[0 + 4(1) + 0\bigr] = \frac{2\pi}{3} \approx 2.094395$.
* **Compuesta ($n = 6$, $h = \pi/6$):** $3$ parábolas de Lagrange dan $\approx 2.000863$ (error absoluto $\approx 8.63 \times 10^{-4}$).

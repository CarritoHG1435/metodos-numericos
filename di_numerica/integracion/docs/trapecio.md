# Regla del Trapecio (Simple y Compuesta)

Para aproximar la integral definida $\int_a^b f(x)\,dx$, la integración numérica sustituye $f(x)$ por un **polinomio interpolante de Lagrange** $P(x)$:

$$
\int_a^b f(x)\,dx \approx \int_a^b P(x)\,dx
$$

La **regla del trapecio** corresponde al caso de **2 puntos** por subintervalo (polinomio lineal $P_1(x)$).

---

## 1. Regla del Trapecio Simple ($n = 1$)

Consideremos dos puntos $(x_0, f_0)$ y $(x_1, f_1)$ con $x_0 = a$, $x_1 = b$ y $h = x_1 - x_0 = b - a$.

El polinomio interpolante de Lagrange de grado $1$ es:

$$
P_1(x) = \frac{x - x_1}{x_0 - x_1}\,f_0 + \frac{x - x_0}{x_1 - x_0}\,f_1 = \frac{x - x_1}{-h}\,f_0 + \frac{x - x_0}{h}\,f_1
$$

Integrando $P_1(x)$ en $[x_0, x_1]$:

$$
\begin{aligned}
\int_{x_0}^{x_1} P_1(x)\,dx
&= \int_{x_0}^{x_1} \frac{x - x_1}{-h}\,f_0\,dx + \int_{x_0}^{x_1} \frac{x - x_0}{h}\,f_1\,dx \\[6pt]
&= -\frac{f_0}{h}\left.\frac{(x - x_1)^2}{2}\right|_{x_0}^{x_1} + \frac{f_1}{h}\left.\frac{(x - x_0)^2}{2}\right|_{x_0}^{x_1} \\[6pt]
&= -\frac{f_0}{2h}\bigl[0 - (-h)^2\bigr] + \frac{f_1}{2h}\bigl[h^2 - 0\bigr] = \frac{h}{2}(f_0 + f_1)
\end{aligned}
$$

Por lo tanto:

$$
\int_{x_0}^{x_1} f(x)\,dx \approx \frac{h}{2}\bigl[f_0 + f_1\bigr], \qquad E = -\frac{h^3}{12}\,f''(\xi), \quad \xi \in (x_0, x_1)
$$

---

## 2. Regla del Trapecio Compuesta ($n \ge 1$)

Para mejorar la precisión se particiona el intervalo $[a, b]$ en $n$ subintervalos iguales:

$$
h = \frac{b - a}{n}, \qquad x_i = a + i h \quad (i = 0, 1, \dots, n), \qquad x_0 = a,\; x_n = b
$$

Aplicando la regla del trapecio en cada subintervalo $I_i = [x_i, x_{i+1}]$ y sumando las áreas parciales $A_i$:

$$
\begin{aligned}
\int_{x_0}^{x_n} f(x)\,dx
&= \sum_{i=0}^{n-1} A_i = I_0 + I_1 + \cdots + I_{n-1} \\[6pt]
&\approx \frac{h}{2}(f_0 + f_1) + \frac{h}{2}(f_1 + f_2) + \cdots + \frac{h}{2}(f_{n-1} + f_n) \\[6pt]
&= \frac{h}{2}\left[f_0 + 2\sum_{i=1}^{n-1} f_i + f_n\right]
\end{aligned}
$$

### Error de truncamiento (compuesta)

$$
E = -\frac{b - a}{12}\,h^2\,f''(\xi) = -\frac{(b - a)^3}{12n^2}\,f''(\xi), \qquad \xi \in (a, b)
$$

El método compuesto tiene orden de precisión $O(h^2)$ y es exacto para cualquier polinomio de grado $\le 1$.

---

## Ejemplo

Aproximar $\int_0^{\pi} \sin(x)\,dx = 2$:
* **Simple ($n = 1$, $h = \pi$):** $\frac{\pi}{2}[\sin(0) + \sin(\pi)] = 0$ (la recta secante $P_1(x) = 0$ une los dos ceros de $\sin(x)$).
* **Compuesta ($n = 6$, $h = \pi/6$):**
  $$
  \frac{\pi}{12}\Bigl[0 + 2\bigl(\sin\tfrac{\pi}{6} + \sin\tfrac{2\pi}{6} + \sin\tfrac{3\pi}{6} + \sin\tfrac{4\pi}{6} + \sin\tfrac{5\pi}{6}\bigr) + 0\Bigr] \approx 1.954097
  $$

# Método de Runge-Kutta de Orden 3 (RK3)

Los **métodos de Runge-Kutta** permiten alcanzar el mismo orden de precisión que el desarrollo de Taylor de orden $p$ sin necesidad de calcular analíticamente las derivadas totales sucesivas de $f(t, y)$. En particular, el **método de Runge-Kutta de orden 3 (RK3)** utiliza tres evaluaciones de la función $f$ por cada paso para lograr un error de truncamiento local y global de orden $O(h^3)$, mejorando notablemente la exactitud frente a Euler ($O(h)$) y RK2 ($O(h^2)$).

---

## Planteamiento del PVI y fundamento matemático

Consideremos el problema de valor inicial (PVI):

$$
y'(t) = f(t, y), \qquad a \le t \le b, \qquad y(a) = \alpha_0
$$

Dividiendo $[a, b]$ en $n$ subintervalos uniformes de longitud $h = \dfrac{b - a}{n}$ con nodos $t_i = a + i h$ ($i = 0, 1, \dots, n$), el método de Taylor de orden $3$ avanza mediante:

$$
y(t_{i+1}) = y(t_i) + h\,T^{(3)}\!\bigl(t_i, y(t_i)\bigr) + O(h^4)
$$

donde el operador incremental de orden $3$ es:

$$
T^{(3)}(t, y) = f(t, y) + \frac{h}{2}f'(t, y) + \frac{h^2}{6}f''(t, y)
$$

con derivadas totales respecto a $t$:

$$
\begin{aligned}
f'(t, y) &= f_t + f_y\,f \\
f''(t, y) &= f_{tt} + 2f_{ty}\,f + f_{yy}\,f^2 + f_y(f_t + f_y\,f)
\end{aligned}
$$

La familia de métodos RK3 reemplaza $T^{(3)}(t_i, w_i)$ por una combinación lineal ponderada de tres pendientes $k_1, k_2, k_3$ evaluadas únicamente sobre $f$:

$$
w_{i+1} = w_i + h\bigl(c_1 k_1 + c_2 k_2 + c_3 k_3\bigr)
$$

de modo que el desarrollo de Taylor en dos variables de la combinación coincida término a término con $T^{(3)}(t_i, w_i)$ hasta potencias de orden $h^2$ (lo que garantiza un error de un paso de orden $O(h^4)$ y un error local de truncamiento $O(h^3)$).

---

## Fórmulas del método (RK3 clásico de Kutta)

La elección clásica de parámetros debida a Kutta ($c_1 = \frac{1}{6}$, $c_2 = \frac{4}{6}$, $c_3 = \frac{1}{6}$) define el método de **Runge-Kutta de orden 3**:

$$
w_0 = \alpha_0, \qquad w_{i+1} = w_i + \frac{h}{6}(k_1 + 4k_2 + k_3), \qquad i = 0, 1, \dots, n - 1
$$

donde las tres pendientes (etapas) se evalúan secuencialmente como:

$$
\begin{aligned}
k_1 &= f(t_i,\; w_i) \\
k_2 &= f\!\left(t_i + \frac{h}{2},\; w_i + \frac{h}{2}k_1\right) \\
k_3 &= f(t_i + h,\; w_i - h\,k_1 + 2h\,k_2)
\end{aligned}
$$

### Verificación de coincidencia con Taylor de orden 3

Expandiendo $k_2$ y $k_3$ en serie de Taylor en dos variables alrededor de $(t_i, w_i)$ hasta términos de orden $O(h^2)$:

$$
\begin{aligned}
k_1 &= f \\
k_2 &= f + \frac{h}{2}(f_t + f_y f) + \frac{h^2}{8}\bigl(f_{tt} + 2f_{ty}f + f_{yy}f^2\bigr) + O(h^3) \\
k_3 &= f\!\left(t_i + h,\; w_i + h f + h^2 f' + O(h^3)\right) \\
    &= f + h(f_t + f_y f) + h^2 f_y f' + \frac{h^2}{2}\bigl(f_{tt} + 2f_{ty}f + f_{yy}f^2\bigr) + O(h^3)
\end{aligned}
$$

Al formar la combinación $\dfrac{1}{6}(k_1 + 4k_2 + k_3)$:

$$
\begin{aligned}
\frac{1}{6}(k_1 + 4k_2 + k_3)
&= \frac{1 + 4 + 1}{6}f + \frac{4\!\left(\frac{1}{2}\right) + 1}{6}h f' + \frac{4\!\left(\frac{1}{8}\right) + \frac{1}{2}}{6}h^2\bigl(f_{tt} + 2f_{ty}f + f_{yy}f^2\bigr) + \frac{1}{6}h^2 f_y f' + O(h^3) \\
&= f + \frac{h}{2}f' + \frac{h^2}{6}f'' + O(h^3) = T^{(3)}(t_i, w_i) + O(h^3)
\end{aligned}
$$

Queda demostrado que la fórmula reproduce exactamente el método de Taylor de orden $3$ sin calcular derivadas parciales.

---

## Relación con la Regla de Simpson 1/3

Cuando el lado derecho de la ecuación diferencial depende únicamente de la variable independiente $t$, es decir $y'(t) = g(t)$, el PVI equivale al cálculo de la integral definida:

$$
y(t_{i+1}) - y(t_i) = \int_{t_i}^{t_i + h} g(t)\,dt
$$

En este caso particular, las tres etapas de RK3 se reducen directamente a evaluaciones de $g$ en los extremos y el punto medio del intervalo $[t_i, t_i + h]$:

$$
\begin{aligned}
k_1 &= g(t_i) \\
k_2 &= g\!\left(t_i + \frac{h}{2}\right) \\
k_3 &= g(t_i + h)
\end{aligned}
$$

Sustituyendo en la fórmula de avance de RK3:

$$
w_{i+1} = w_i + \frac{h}{6}\left[g(t_i) + 4g\!\left(t_i + \frac{h}{2}\right) + g(t_i + h)\right]
$$

Si denotamos el subpaso $\Delta t = \dfrac{h}{2}$ (tres nodos equiespaciados $t_i$, $t_i + \Delta t$, $t_i + 2\Delta t$), el factor $\dfrac{h}{6}$ es precisamente $\dfrac{\Delta t}{3}$, por lo que:

$$
w_{i+1} - w_i = \frac{\Delta t}{3}\bigl[g(t_i) + 4g(t_i + \Delta t) + g(t_i + 2\Delta t)\bigr]
$$

> **Observación:** Cuando $f(t, y) = g(t)$, el método RK3 coincide exactamente con la **Regla de Simpson 1/3 simple** aplicada en $[t_i, t_i + h]$. Como Simpson 1/3 integra de manera exacta polinomios de hasta grado $3$, en problemas de cuadratura pura ($y' = g(t)$) el método RK3 alcanza orden efectivo $O(h^4)$ en cada paso, aunque para EDOs generales con dependencia en $y$ su orden global sigue siendo $O(h^3)$.

---

## Análisis de error y consideraciones prácticas

* **Error local de truncamiento:**
  $$
  \tau_{i+1}(h) = \frac{y(t_{i+1}) - y(t_i)}{h} - \frac{1}{6}(k_1 + 4k_2 + k_3) = O(h^3)
  $$
  (el error introducido en un solo paso desde el valor exacto es $O(h^4)$).
* **Error global:** Si $f$ satisface una condición de Lipschitz en $y$ y es de clase $C^3$, el error acumulado en $[a, b]$ satisface $\lvert y(t_i) - w_i \rvert = O(h^3)$.
* **Costo computacional:** Requiere **$3$ evaluaciones de $f$ por paso**. Frente a RK2 ($2$ evaluaciones, orden $O(h^2)$), gana un orden completo con solo una evaluación adicional; frente a RK4 ($4$ evaluaciones, orden $O(h^4)$), resulta ligeramente más económico cuando $f$ es costosa, aunque en la práctica suele preferirse RK4 salvo que se requiera específicamente orden $3$ (por ejemplo, en pares acoplados RK23/RK32 o integradores de bajo almacenamiento).

---

## Ejemplo desarrollado

Aproximar la solución del problema de valor inicial:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5
$$

utilizando el método RK3 con $n = 10$ subintervalos, es decir, tamaño de paso:

$$
h = \frac{2 - 0}{10} = 0.2
$$

### Solución analítica exacta

Para verificar la precisión, resolvemos la EDO lineal $y' - y = 1 - t^2$ con $y(0) = 0.5$:

$$
y(t) = (t + 1)^2 - 0.5e^t
$$

Comprobación rápida: $y'(t) = 2(t+1) - 0.5e^t = \bigl[(t+1)^2 - 0.5e^t\bigr] - t^2 + 1 = y - t^2 + 1$, y $y(0) = 1 - 0.5 = 0.5$. En el extremo final, $y(2) = 9 - 0.5e^2 \approx 5.305472$.

### Cálculos paso a paso (primeras dos iteraciones)

**Paso $i = 0$ ($t_0 = 0.0$, $w_0 = 0.5$):**

$$
\begin{aligned}
k_1 &= f(0.0,\; 0.5) = 0.5 - 0.0^2 + 1 = 1.500000 \\
k_2 &= f\!\left(0.0 + 0.1,\; 0.5 + 0.1(1.5)\right) = f(0.1,\; 0.65) = 0.65 - 0.1^2 + 1 = 1.640000 \\
k_3 &= f\!\left(0.0 + 0.2,\; 0.5 - 0.2(1.5) + 0.4(1.64)\right) = f(0.2,\; 0.856) = 0.856 - 0.2^2 + 1 = 1.816000 \\
w_1 &= 0.5 + \frac{0.2}{6}\bigl[1.500000 + 4(1.640000) + 1.816000\bigr] = 0.5 + \frac{0.2}{6}(9.876000) = 0.829200
\end{aligned}
$$

Valor exacto en $t_1 = 0.2$: $y(0.2) = 1.2^2 - 0.5e^{0.2} \approx 0.829299$, por lo que el error absoluto es $\lvert y(0.2) - w_1 \rvert \approx 9.862 \times 10^{-5}$.

**Paso $i = 1$ ($t_1 = 0.2$, $w_1 = 0.829200$):**

$$
\begin{aligned}
k_1 &= f(0.2,\; 0.829200) = 0.829200 - 0.2^2 + 1 = 1.789200 \\
k_2 &= f(0.3,\; 0.829200 + 0.1 \cdot 1.789200) = f(0.3,\; 1.008120) = 1.008120 - 0.3^2 + 1 = 1.918120 \\
k_3 &= f(0.4,\; 0.829200 - 0.2 \cdot 1.789200 + 0.4 \cdot 1.918120) = f(0.4,\; 1.238608) = 1.238608 - 0.4^2 + 1 = 2.078608 \\
w_2 &= 0.829200 + \frac{0.2}{6}\bigl[1.789200 + 4(1.918120) + 2.078608\bigr] \approx 1.213876
\end{aligned}
$$

### Tabla completa de resultados ($h = 0.2$, $n = 10$)

| $i$ | $t_i$ | $w_i$ | $k_1$ | $k_2$ | $k_3$ | $y(t_i)$ exacta | Error absoluto |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | $0.500000$ | $1.500000$ | $1.640000$ | $1.816000$ | $0.500000$ | $0$ |
| $1$ | $0.2$ | $0.829200$ | $1.789200$ | $1.918120$ | $2.078608$ | $0.829299$ | $9.862 \times 10^{-5}$ |
| $2$ | $0.4$ | $1.213876$ | $2.053876$ | $2.169264$ | $2.310807$ | $1.214088$ | $2.114 \times 10^{-4}$ |
| $3$ | $0.6$ | $1.648601$ | $2.288601$ | $2.387461$ | $2.505865$ | $1.648941$ | $3.397 \times 10^{-4}$ |
| $4$ | $0.8$ | $2.126745$ | $2.486745$ | $2.565419$ | $2.655563$ | $2.127230$ | $4.850 \times 10^{-4}$ |
| $5$ | $1.0$ | $2.640211$ | $2.640211$ | $2.694232$ | $2.749861$ | $2.640859$ | $6.484 \times 10^{-4}$ |
| $6$ | $1.2$ | $3.179111$ | $2.739111$ | $2.763022$ | $2.776497$ | $3.179942$ | $8.309 \times 10^{-4}$ |
| $7$ | $1.4$ | $3.731367$ | $2.771367$ | $2.758504$ | $2.720495$ | $3.732400$ | $1.033 \times 10^{-3}$ |
| $8$ | $1.6$ | $4.282230$ | $2.722230$ | $2.664453$ | $2.563565$ | $4.283484$ | $1.254 \times 10^{-3}$ |
| $9$ | $1.8$ | $4.813683$ | $2.573683$ | $2.461052$ | $2.283367$ | $4.815176$ | $1.493 \times 10^{-3}$ |
| $10$ | $2.0$ | **$5.303725$** | — | — | — | **$5.305472$** | **$1.747 \times 10^{-3}$** |

Al finalizar en $t_{10} = 2.0$, RK3 obtiene $w_{10} = 5.303725$ frente al valor exacto $y(2) = 5.305472$, con un error absoluto final de $\lvert y(2) - w_{10} \rvert \approx 1.747 \times 10^{-3}$.

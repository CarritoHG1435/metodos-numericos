# Método de Runge-Kutta de Orden 2 (RK2 — Punto Medio)

Aunque el método de Taylor de orden $n$ alcanza una precisión $O(h^n)$, requiere calcular simbólicamente las derivadas totales de $f(t, y)$ hasta orden $n - 1$. Los **métodos de Runge-Kutta (RK)** resuelven esta dificultad obteniendo el mismo orden de precisión mediante combinaciones de evaluaciones de $f(t, y)$ sin derivación simbólica.

El **método RK2 del Punto Medio** iguala el desarrollo de Taylor de orden $2$ utilizando $2$ evaluaciones de $f$ por paso y alcanza un orden de convergencia global $O(h^2)$.

---

## Polinomio de Taylor en dos variables (herramienta previa)

Para deducir los esquemas de Runge-Kutta se emplea el desarrollo de Taylor de una función de dos variables $f(t, y)$ alrededor de $(t_0, y_0)$:

$$
\begin{aligned}
f(t, y)
&= f(t_0, y_0) + \left[(t - t_0)\frac{\partial f}{\partial t}(t_0, y_0) + (y - y_0)\frac{\partial f}{\partial y}(t_0, y_0)\right] \\[4pt]
&\quad + \frac{1}{2!}\left[(t - t_0)^2\frac{\partial^2 f}{\partial t^2}(t_0, y_0) + 2(t - t_0)(y - y_0)\frac{\partial^2 f}{\partial t\partial y}(t_0, y_0) + (y - y_0)^2\frac{\partial^2 f}{\partial y^2}(t_0, y_0)\right] + \dots \\[4pt]
&\quad + \frac{1}{n!}\sum_{k=0}^{n} \binom{n}{k} (t - t_0)^{n-k}(y - y_0)^k\,\frac{\partial^n f}{\partial t^{n-k}\partial y^k}(t_0, y_0) + R_{n+1}(t, y)
\end{aligned}
$$

donde $\binom{n}{k} = \dfrac{n!}{(n - k)!\,k!}$ son los coeficientes binomiales.

### Ejemplo auxiliar (del apunte)

Obtener el polinomio de Taylor alrededor de $(1, 1)$ para $f(t, y) = 2t^2 y + 3t y^3$.

1. **Evaluación y derivadas parciales en $(1, 1)$:**
   * **Orden $0$:** $f(1, 1) = 5$.
   * **Orden $1$:** $f_t = 4ty + 3y^3 \implies f_t(1, 1) = 7$; $\quad f_y = 2t^2 + 9ty^2 \implies f_y(1, 1) = 11$.
   * **Orden $2$:** $f_{tt} = 4y \implies 4$; $\quad f_{ty} = 4t + 9y^2 \implies 13$; $\quad f_{yy} = 18ty \implies 18$.
   * **Orden $3$:** $f_{ttt} = 0$; $\quad f_{tty} = 4$; $\quad f_{tyy} = 18y \implies 18$; $\quad f_{yyy} = 18t \implies 18$.
   * **Orden $4$:** $\dfrac{\partial^4 f}{\partial t\partial y^3} = 18$ y todas las demás derivadas de orden $4$ (y todas las de orden $\ge 5$) son nulas.

2. **Polinomio de grado $3$ (con factores binomiales $\binom{3}{1} = 3$ y $\binom{3}{2} = 3$):**
   $$
   \begin{aligned}
   P_3(t, y)
   &= 5 + 7(t - 1) + 11(y - 1) + \frac{1}{2}\Bigl[4(t - 1)^2 + 2(13)(t - 1)(y - 1) + 18(y - 1)^2\Bigr] \\[4pt]
   &\quad + \frac{1}{6}\Bigl[3(4)(t - 1)^2(y - 1) + 3(18)(t - 1)(y - 1)^2 + 18(y - 1)^3\Bigr] \\[4pt]
   &= 2t^2 y + 9ty^2 - 9ty + 3t + 3y^3 - 9y^2 + 9y - 3
   \end{aligned}
   $$

3. **Término de grado $4$:** Incorporando $\frac{1}{4!}\bigl[\binom{4}{3}(18)(t - 1)(y - 1)^3\bigr] = 3(t - 1)(y - 1)^3$ se verifica que $P_3(t, y) + 3(t - 1)(y - 1)^3 = 2t^2 y + 3t y^3 = f(t, y)$ de forma exacta, pues el resto de orden $5$ es cero.

---

## Deducción del método RK2 (Punto Medio)

Partimos del método de Taylor de orden $2$ para el PVI $y' = f(t, y)$, $y(a) = \alpha_0$:

$$
w_0 = \alpha_0, \qquad w_{i+1} = w_i + h\,T^{(2)}(t_i, w_i)
$$

donde, aplicando la regla de la cadena $f'(t, y) = \dfrac{\partial f}{\partial t} + \dfrac{\partial f}{\partial y}\,f(t, y)$:

$$
T^{(2)}(t, y) = f(t, y) + \frac{h}{2}f'(t, y) = f(t, y) + \frac{h}{2}\frac{\partial f}{\partial t}(t, y) + \frac{h}{2}\frac{\partial f}{\partial y}(t, y)\,f(t, y) \qquad \text{(I)}
$$

El método RK2 busca aproximar el operador $T^{(2)}(t, y)$ mediante una única evaluación escalada de $f$:

$$
T^{(2)}(t, y) \approx a\,f(t + \alpha,\, y + \beta)
$$

donde $a$, $\alpha$ y $\beta$ son incógnitas a determinar. Expandiendo $f(t + \alpha, y + \beta)$ por Taylor de primer orden alrededor de $(t, y)$:

$$
a\,f(t + \alpha,\, y + \beta) = a\,f(t, y) + a\alpha\,\frac{\partial f}{\partial t}(t, y) + a\beta\,\frac{\partial f}{\partial y}(t, y) + O(h^2)
$$

Igualando término a término con $\text{(I)}$:

$$
a = 1, \qquad a\alpha = \frac{h}{2} \implies \alpha = \frac{h}{2}, \qquad a\beta = \frac{h}{2}f(t, y) \implies \beta = \frac{h}{2}f(t, y)
$$

Sustituyendo estos parámetros en la recurrencia se obtiene la **fórmula del método RK2 (Punto Medio)**:

$$
w_0 = \alpha_0, \qquad k_1 = f(t_i, w_i), \qquad k_2 = f\!\left(t_i + \frac{h}{2},\; w_i + \frac{h}{2}k_1\right), \qquad w_{i+1} = w_i + h\,k_2
$$

o equivalentemente:

$$
w_{i+1} = w_i + h\,f\!\left(t_i + \frac{h}{2},\; w_i + \frac{h}{2}f(t_i, w_i)\right) \qquad (i = 0, 1, \dots, n - 1)
$$

---

## Análisis de error y variantes de la familia RK2

* **Orden local y global:** Al igualar el desarrollo de Taylor hasta el término en $h$, el error de un paso es $O(h^3)$ y el error local de truncamiento resulta $\tau_{i+1}(h) = O(h^2)$. Bajo continuidad de Lipschitz de $f$, el **error global es de orden $O(h^2)$**.
* **Costo computacional:** Exige **$2$ evaluaciones de $f$ por paso** ($k_1$ al inicio del intervalo y $k_2$ en el punto medio predicho).
* **Interpretación geométrica:** $k_1$ estima la pendiente inicial para dar un medio paso de Euler hasta $(t_i + h/2,\; w_i + \frac{h}{2}k_1)$, y luego se utiliza la pendiente $k_2$ en ese punto medio para avanzar todo el paso $h$ desde $(t_i, w_i)$.

> **Observación:** Al plantear la combinación más general $w_{i+1} = w_i + h(c_1 k_1 + c_2 k_2)$ se obtiene una familia uniparamétrica de métodos RK2 de orden $O(h^2)$. El método del **Punto Medio** corresponde a $c_1 = 0,\, c_2 = 1$; otra elección clásica es $c_1 = c_2 = \frac{1}{2}$ con $k_2 = f(t_i + h, w_i + h k_1)$, conocida como **método de Heun (o Euler mejorado)**.

---

## Ejemplo desarrollado

Aproximar la solución del PVI:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5
$$

mediante RK2 (Punto Medio) con $n = 10$ subintervalos ($h = \dfrac{2 - 0}{10} = 0.2$), y comparar con la solución analítica exacta:

$$
y(t) = (t + 1)^2 - 0.5e^t, \qquad y(2) = 9 - 0.5e^2 \approx 5.305472
$$

### 1. Cálculo explícito de los primeros pasos

Partiendo de $t_0 = 0.0$ y $w_0 = 0.5$, con $\frac{h}{2} = 0.1$:

* **Paso $i = 0$ ($t_0 = 0.0 \to t_1 = 0.2$):**
  $$
  \begin{aligned}
  k_1 &= f(0.0,\, 0.5) = 0.5 - 0.0^2 + 1 = 1.500000 \\
  k_2 &= f(0.0 + 0.1,\; 0.5 + 0.1 \cdot 1.500000) = f(0.1,\, 0.650000) = 0.65 - 0.01 + 1 = 1.640000 \\
  w_1 &= 0.5 + 0.2\,(1.640000) = 0.828000
  \end{aligned}
  $$
  Valor exacto: $y(0.2) = 0.829299$, error absoluto $0.001299$.

* **Paso $i = 1$ ($t_1 = 0.2 \to t_2 = 0.4$):**
  $$
  \begin{aligned}
  k_1 &= f(0.2,\, 0.828000) = 0.828000 - 0.2^2 + 1 = 1.788000 \\
  k_2 &= f(0.2 + 0.1,\; 0.828000 + 0.1 \cdot 1.788000) = f(0.3,\, 1.006800) = 1.0068 - 0.09 + 1 = 1.916800 \\
  w_2 &= 0.828000 + 0.2\,(1.916800) = 1.211360
  \end{aligned}
  $$
  Valor exacto: $y(0.4) = 1.214088$, error absoluto $0.002728$.

* **Paso $i = 2$ ($t_2 = 0.4 \to t_3 = 0.6$):**
  $$
  \begin{aligned}
  k_1 &= f(0.4,\, 1.211360) = 2.051360 \\
  k_2 &= f(0.5,\, 1.211360 + 0.1 \cdot 2.051360) = f(0.5,\, 1.416496) = 2.166496 \\
  w_3 &= 1.211360 + 0.2\,(2.166496) \approx 1.644659
  \end{aligned}
  $$
  Valor exacto: $y(0.6) = 1.648941$, error absoluto $0.004281$.

### 2. Tabla completa de iteraciones ($h = 0.2$, $n = 10$)

| $i$ | $t_i$ | $w_i$ | $k_1$ | $k_2$ | $w_{i+1}$ | $y(t_i)$ exacta | Error absoluto |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | $0.500000$ | $1.500000$ | $1.640000$ | $0.828000$ | $0.500000$ | $0.000000$ |
| $1$ | $0.2$ | $0.828000$ | $1.788000$ | $1.916800$ | $1.211360$ | $0.829299$ | $0.001299$ |
| $2$ | $0.4$ | $1.211360$ | $2.051360$ | $2.166496$ | $1.644659$ | $1.214088$ | $0.002728$ |
| $3$ | $0.6$ | $1.644659$ | $2.284659$ | $2.383125$ | $2.121284$ | $1.648941$ | $0.004281$ |
| $4$ | $0.8$ | $2.121284$ | $2.481284$ | $2.559413$ | $2.633167$ | $2.127230$ | $0.005945$ |
| $5$ | $1.0$ | $2.633167$ | $2.633167$ | $2.686483$ | $3.170463$ | $2.640859$ | $0.007692$ |
| $6$ | $1.2$ | $3.170463$ | $2.730463$ | $2.753510$ | $3.721165$ | $3.179942$ | $0.009478$ |
| $7$ | $1.4$ | $3.721165$ | $2.761165$ | $2.747282$ | $4.270622$ | $3.732400$ | $0.011235$ |
| $8$ | $1.6$ | $4.270622$ | $2.710622$ | $2.651684$ | $4.800959$ | $4.283484$ | $0.012862$ |
| $9$ | $1.8$ | $4.800959$ | $2.560959$ | $2.447054$ | $5.290369$ | $4.815176$ | $0.014218$ |
| $10$ | $2.0$ | **$5.290369$** | — | — | — | **$5.305472$** | **$0.015102$** |

Al finalizar en $t = 2.0$, RK2 obtiene $w_{10} = 5.290369$ con un error absoluto de $\lvert y(2) - w_{10}\rvert = 0.015102$, sin necesidad de calcular ninguna derivada de $f(t, y)$.

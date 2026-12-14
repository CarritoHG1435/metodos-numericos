# Métodos Multipaso Explícitos de Adams-Bashforth

Los métodos de un paso vistos previamente (Euler, Taylor y Runge-Kutta) calculan la aproximación $w_{i+1}$ utilizando únicamente información del nodo inmediatamente anterior $(t_i, w_i)$. En cambio, los **métodos multipaso de Adams-Bashforth** aprovechan la historia de los $m$ puntos previos $(t_i, w_i), (t_{i-1}, w_{i-1}), \dots, (t_{i-m+1}, w_{i-m+1})$ para avanzar al siguiente nodo.

Al reutilizar evaluaciones ya calculadas de $f(t, y)$, un método explícito de Adams-Bashforth de $m$ pasos alcanza un orden de precisión $O(h^m)$ realizando **una sola evaluación nueva de $f$ por paso** (frente a las $4$ evaluaciones por paso del método RK4), lo cual reduce sustancialmente el costo computacional en integraciones largas.

---

## Planteamiento del PVI y arranque multipaso

Consideremos el problema de valor inicial (PVI):

$$
y'(t) = f(t, y), \qquad a \le t \le b, \qquad y(a) = \alpha_0
$$

sobre una partición uniforme de $[a, b]$ en $n \in \mathbb{Z}^+$ subintervalos ($n \ge m$) de tamaño $h = \frac{b - a}{n}$, con nodos $t_k = a + kh$ para $k = 0, 1, \dots, n$.

Un método multipaso explícito de **$m$ pasos** emplea $m$ aproximaciones previas $w_i, w_{i+1}, \dots, w_{i+m-1}$ para obtener el nuevo valor $w_{i+m}$ ($i = 0, 1, \dots, n - m$). De manera equivalente, reindexando respecto al último punto conocido $t_i$, la primera aproximación calculada con el esquema multipaso es $w_m$ a partir de $w_0, w_1, \dots, w_{m-1}$.

Como inicialmente solo se conoce la condición inicial $w_0 = \alpha_0$, los $m - 1$ valores de arranque faltantes ($w_1, \dots, w_{m-1}$) deben generarse con un método de un paso de orden al menos igual al del esquema multipaso. En la práctica se utiliza **Runge-Kutta clásico de orden 4 (RK4)** para garantizar que el error inicial no degrade la precisión global $O(h^m)$.

---

## Deducción para $m = 3$ por integración de Lagrange

Partiendo del Teorema Fundamental del Cálculo sobre el subintervalo $[t_i, t_{i+1}]$:

$$
y(t_{i+1}) - y(t_i) = \int_{t_i}^{t_{i+1}} y'(t)\,dt = \int_{t_i}^{t_{i+1}} f(t, y(t))\,dt
$$

Para el caso de $m = 3$ pasos con $i = 2$, se suponen conocidas las aproximaciones $(t_0, w_0)$, $(t_1, w_1)$ y $(t_2, w_2)$, y se definen las pendientes evaluadas:

$$
f_0 = f(t_0, w_0), \qquad f_1 = f(t_1, w_1), \qquad f_2 = f(t_2, w_2)
$$

Para aproximar $\int_{t_2}^{t_3} f(t, y(t))\,dt$, se sustituye $f(t, y(t))$ por el **polinomio interpolante de Lagrange** $P(t)$ de grado $2$ que pasa por $(t_0, f_0)$, $(t_1, f_1)$ y $(t_2, f_2)$:

$$
P(t) = \frac{(t - t_1)(t - t_2)}{(t_0 - t_1)(t_0 - t_2)}f_0 + \frac{(t - t_0)(t - t_2)}{(t_1 - t_0)(t_1 - t_2)}f_1 + \frac{(t - t_0)(t - t_1)}{(t_2 - t_0)(t_2 - t_1)}f_2
$$

Dado que los nodos son equiespaciados ($t_1 - t_0 = h$, $t_2 - t_1 = h$ y $t_2 - t_0 = 2h$), se reescriben los factores en términos de $(t - t_1)$ en el primer término y de $(t - t_0)$ en los dos restantes:

$$
\begin{aligned}
(t - t_1)(t - t_2) &= (t - t_1)(t - t_1 - h) = (t - t_1)^2 - h(t - t_1), & (t_0 - t_1)(t_0 - t_2) &= (-h)(-2h) = 2h^2 \\
(t - t_0)(t - t_2) &= (t - t_0)(t - t_0 - 2h) = (t - t_0)^2 - 2h(t - t_0), & (t_1 - t_0)(t_1 - t_2) &= (h)(-h) = -h^2 \\
(t - t_0)(t - t_1) &= (t - t_0)(t - t_0 - h) = (t - t_0)^2 - h(t - t_0), & (t_2 - t_0)(t_2 - t_1) &= (2h)(h) = 2h^2
\end{aligned}
$$

Así, el polinomio queda:

$$
P(t) = \frac{f_0}{2h^2}\bigl[(t - t_1)^2 - h(t - t_1)\bigr] - \frac{f_1}{h^2}\bigl[(t - t_0)^2 - 2h(t - t_0)\bigr] + \frac{f_2}{2h^2}\bigl[(t - t_0)^2 - h(t - t_0)\bigr]
$$

Calculando la antiderivada término a término:

$$
\int P(t)\,dt = \frac{f_0}{2h^2}\left[\frac{(t - t_1)^3}{3} - \frac{h(t - t_1)^2}{2}\right] - \frac{f_1}{h^2}\left[\frac{(t - t_0)^3}{3} - \frac{2h(t - t_0)^2}{2}\right] + \frac{f_2}{2h^2}\left[\frac{(t - t_0)^3}{3} - \frac{h(t - t_0)^2}{2}\right] + C
$$

Evaluando la integral definida en $[t_2, t_3]$, donde $t_3 - t_1 = 2h$, $t_2 - t_1 = h$, $t_3 - t_0 = 3h$ y $t_2 - t_0 = 2h$:

$$
\begin{aligned}
\int_{t_2}^{t_3} P(t)\,dt &= \frac{f_0}{2h^2}\left[\frac{8h^3}{3} - \frac{4h^3}{2} - \frac{h^3}{3} + \frac{h^3}{2}\right] - \frac{f_1}{h^2}\left[\frac{27h^3}{3} - \frac{18h^3}{2} - \frac{8h^3}{3} + \frac{8h^3}{2}\right] \\
&\quad + \frac{f_2}{2h^2}\left[\frac{27h^3}{3} - \frac{9h^3}{2} - \frac{8h^3}{3} + \frac{4h^3}{2}\right] \\[6pt]
&= \frac{f_0}{2h^2}\left(\frac{5}{6}h^3\right) - \frac{f_1}{h^2}\left(\frac{4}{3}h^3\right) + \frac{f_2}{2h^2}\left(\frac{23}{6}h^3\right) \\[6pt]
&= \frac{5}{12}h f_0 - \frac{4}{3}h f_1 + \frac{23}{12}h f_2 = \frac{h}{12}\bigl[23f_2 - 16f_1 + 5f_0\bigr]
\end{aligned}
$$

Sustituyendo en $y(t_3) \approx y(t_2) + \int_{t_2}^{t_3} P(t)\,dt$, se obtiene $w_3 = w_2 + \frac{h}{12}[23f_2 - 16f_1 + 5f_0]$, y en forma general para todo $i \ge 2$:

$$
w_{i+1} = w_i + \frac{h}{12}\bigl[23f(t_i, w_i) - 16f(t_{i-1}, w_{i-1}) + 5f(t_{i-2}, w_{i-2})\bigr]
$$

---

## Fórmulas de 2, 3 y 4 pasos

Repitiendo la integración del polinomio interpolante de Lagrange sobre $[t_i, t_{i+1}]$ a partir de $m$ nodos previos ($t_{i-m+1}, \dots, t_i$) con $f_k = f(t_k, w_k)$, se obtienen los esquemas de Adams-Bashforth más utilizados:

* **2 pasos ($O(h^2)$, arranque $w_1$ con RK4):**
  $$
  w_{i+1} = w_i + \frac{h}{2}\bigl[3f_i - f_{i-1}\bigr], \qquad i = 1, 2, \dots, n - 1
  $$
* **3 pasos ($O(h^3)$, arranque $w_1, w_2$ con RK4):**
  $$
  w_{i+1} = w_i + \frac{h}{12}\bigl[23f_i - 16f_{i-1} + 5f_{i-2}\bigr], \qquad i = 2, 3, \dots, n - 1
  $$
* **4 pasos ($O(h^4)$, arranque $w_1, w_2, w_3$ con RK4):**
  $$
  w_{i+1} = w_i + \frac{h}{24}\bigl[55f_i - 59f_{i-1} + 37f_{i-2} - 9f_{i-3}\bigr], \qquad i = 3, 4, \dots, n - 1
  $$

---

## Análisis de error y eficiencia computacional

Si $y \in C^{m+1}[a, b]$, el residuo de interpolación de Lagrange sobre $m$ nodos está dado por $\frac{y^{(m+1)}(\xi(t))}{m!}\prod_{k=0}^{m-1}(t - t_{i-k})$. Al integrar dicho residuo en $[t_i, t_{i+1}]$ y dividir entre $h$, resulta el **error local de truncamiento** $\tau_{i+1}(h)$:

| Método | Pasos previos ($m$) | Error local de truncamiento $\tau_{i+1}(h)$ | Orden global | Evaluaciones nuevas de $f$ por paso |
| :---: | :---: | :---: | :---: | :---: |
| **Adams-Bashforth 2** | $2$ | $\dfrac{5}{12}h^2 y'''(\xi_i)$ | $O(h^2)$ | $1$ |
| **Adams-Bashforth 3** | $3$ | $\dfrac{3}{8}h^3 y^{(4)}(\xi_i)$ | $O(h^3)$ | $1$ |
| **Adams-Bashforth 4** | $4$ | $\dfrac{251}{720}h^4 y^{(5)}(\xi_i)$ | $O(h^4)$ | $1$ |

> **Observación:** Bajo continuidad de Lipschitz de $f$ respecto a $y$ y utilizando valores de arranque con orden al menos $O(h^m)$ (como RK4), el error global mantiene el orden $O(h^m)$. Aunque su región de estabilidad absoluta es más reducida que la de los métodos implícitos de Adams-Moulton y requiere un tamaño de paso $h$ fijo, Adams-Bashforth reduce a una cuarta parte el número de evaluaciones de $f$ respecto a RK4 en mallas finas y sirve además como **predictor** en los esquemas Predictor–Corrector.

---

## Ejemplo desarrollado

Resolver el PVI estándar del módulo:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5
$$

utilizando el método de **Adams-Bashforth de 4 pasos ($m = 4$)** con $n = 10$ subintervalos ($h = \frac{2 - 0}{10} = 0.2$), e inicializando $w_1, w_2, w_3$ con RK4.

* **Solución analítica exacta:**
  $$
  y(t) = (t + 1)^2 - 0.5e^t
  $$

### 1. Valores de arranque con RK4 ($i = 0, 1, 2, 3$)

Partiendo de $w_0 = 0.5$ en $t_0 = 0.0$, se evalúan los tres primeros pasos con RK4:

* **$i = 0 \to t_1 = 0.2$:**
  $k_1 = 0.300000$, $k_2 = 0.328000$, $k_3 = 0.330800$, $k_4 = 0.358160 \implies w_1 = 0.829293$
* **$i = 1 \to t_2 = 0.4$:**
  $k_1 = 0.357859$, $k_2 = 0.383645$, $k_3 = 0.386223$, $k_4 = 0.411103 \implies w_2 = 1.214076$
* **$i = 2 \to t_3 = 0.6$:**
  $k_1 = 0.410815$, $k_2 = 0.433897$, $k_3 = 0.436205$, $k_4 = 0.458056 \implies w_3 = 1.648922$

Con estos cuatro puntos se calculan las pendientes iniciales $f_k = w_k - t_k^2 + 1$:

$$
f_0 = 1.500000, \qquad f_1 = 1.789293, \qquad f_2 = 2.054076, \qquad f_3 = 2.288922
$$

### 2. Primeros pasos con Adams-Bashforth de 4 pasos

* **Paso $i = 3$ ($t_4 = 0.8$):**
  $$
  \begin{aligned}
  w_4 &= w_3 + \frac{0.2}{24}\bigl[55 f_3 - 59 f_2 + 37 f_1 - 9 f_0\bigr] \\
  &= 1.648922 + \frac{0.2}{24}\bigl[55(2.288922) - 59(2.054076) + 37(1.789293) - 9(1.500000)\bigr] \\
  &= 1.648922 + 0.478367 = 2.127289
  \end{aligned}
  $$
  Evaluación nueva: $f_4 = f(0.8, 2.127289) = 2.127289 - 0.8^2 + 1 = 2.487289$.

* **Paso $i = 4$ ($t_5 = 1.0$):**
  $$
  \begin{aligned}
  w_5 &= w_4 + \frac{0.2}{24}\bigl[55 f_4 - 59 f_3 + 37 f_2 - 9 f_1\bigr] \\
  &= 2.127289 + \frac{0.2}{24}\bigl[55(2.487289) - 59(2.288922) + 37(2.054076) - 9(1.789293)\bigr] \\
  &= 2.127289 + 0.513764 = 2.641053
  \end{aligned}
  $$

### 3. Tabla completa de resultados ($h = 0.2$, $n = 10$)

| $i$ | $t_i$ | Aproximación $w_i$ | Solución exacta $y(t_i)$ | Error absoluto | Origen |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | $0.500000$ | $0.500000$ | $0.000000$ | Inicial |
| $1$ | $0.2$ | $0.829293$ | $0.829299$ | $5.29 \times 10^{-6}$ | RK4 |
| $2$ | $0.4$ | $1.214076$ | $1.214088$ | $1.14 \times 10^{-5}$ | RK4 |
| $3$ | $0.6$ | $1.648922$ | $1.648941$ | $1.86 \times 10^{-5}$ | RK4 |
| $4$ | $0.8$ | $2.127289$ | $2.127230$ | $5.97 \times 10^{-5}$ | Adams-Bashforth |
| $5$ | $1.0$ | $2.641053$ | $2.640859$ | $1.94 \times 10^{-4}$ | Adams-Bashforth |
| $6$ | $1.2$ | $3.180314$ | $3.179942$ | $3.73 \times 10^{-4}$ | Adams-Bashforth |
| $7$ | $1.4$ | $3.733019$ | $3.732400$ | $6.19 \times 10^{-4}$ | Adams-Bashforth |
| $8$ | $1.6$ | $4.284442$ | $4.283484$ | $9.59 \times 10^{-4}$ | Adams-Bashforth |
| $9$ | $1.8$ | $4.816596$ | $4.815176$ | $1.42 \times 10^{-3}$ | Adams-Bashforth |
| $10$ | $2.0$ | $5.307508$ | $5.305472$ | $2.04 \times 10^{-3}$ | Adams-Bashforth |

Al finalizar en $t = 2.0$, Adams-Bashforth de $4$ pasos alcanza $w_{10} \approx 5.307508$ con error absoluto $\lvert y(2.0) - w_{10}\rvert \approx 2.04 \times 10^{-3}$ empleando únicamente $7$ evaluaciones nuevas de $f$ tras el arranque (en comparación, el esquema de $3$ pasos con el mismo paso $h = 0.2$ produce $w_{10} \approx 5.319564$, con error $\approx 1.41 \times 10^{-2}$).

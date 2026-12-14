# Métodos Multipaso Implícitos de Adams-Moulton (Predictor–Corrector)

A diferencia de los métodos explícitos de Adams-Bashforth, los **métodos implícitos de Adams-Moulton** incorporan el nodo futuro $(t_{i+1}, f_{i+1})$ en el polinomio interpolante de Lagrange. Aunque esto hace que la incógnita $w_{i+1}$ aparezca en ambos miembros de la ecuación a través de $f(t_{i+1}, w_{i+1})$, incluir dicho nodo incrementa el orden de precisión a $O(h^{m+1})$ para un esquema de $m$ pasos, reduce drásticamente el coeficiente del error local de truncamiento y amplía la región de estabilidad numérica.

En la práctica, para evitar resolver una ecuación posiblemente no lineal en cada paso, se emplea un esquema **Predictor–Corrector (PECE)**: se predice $w_{i+1}^{(p)}$ con Adams-Bashforth y se corrige con Adams-Moulton en una única evaluación adicional.

---

## Fundamento e integración implícita

Partiendo del problema de valor inicial (PVI) $y'(t) = f(t, y)$ en $[a, b]$ con $y(a) = \alpha_0$ y partición uniforme $t_k = a + kh$ ($h = \frac{b-a}{n}$), el Teorema Fundamental del Cálculo establece:

$$
y(t_{i+1}) - y(t_i) = \int_{t_i}^{t_{i+1}} f(t, y(t))\,dt
$$

En un método de Adams-Moulton de $m$ pasos ($m \ge 1$), la función $f(t, y(t))$ se aproxima mediante el polinomio interpolante de Lagrange $P_m(t)$ de grado $m$ construido sobre los $m + 1$ nodos $\{t_{i-m+1}, \dots, t_i, t_{i+1}\}$, donde $f_k = f(t_k, w_k)$. Al estar $t_{i+1}$ dentro del intervalo de interpolación, el residuo polinómico sobre $[t_i, t_{i+1}]$ es mucho menor que el obtenido por extrapolación en Adams-Bashforth.

---

## Deducción para 2 pasos ($m = 2$, orden $O(h^3)$)

Dados $(t_0, w_0)$ y $(t_1, w_1)$, se desea aproximar $y(t_2) \approx w_2$. Aunque aún no se conoce $w_2$, se incluye el punto $(t_2, f_2)$ con $f_2 = f(t_2, w_2)$ junto con $(t_0, f_0)$ y $(t_1, f_1)$ para formar el polinomio cuadrático de Lagrange:

$$
P_2(t) = \frac{(t - t_1)(t - t_2)}{(t_0 - t_1)(t_0 - t_2)}f_0 + \frac{(t - t_0)(t - t_2)}{(t_1 - t_0)(t_1 - t_2)}f_1 + \frac{(t - t_0)(t - t_1)}{(t_2 - t_0)(t_2 - t_1)}f_2
$$

Usando $t_1 - t_0 = h$, $t_2 - t_1 = h$ y $t_2 - t_0 = 2h$:

$$
P_2(t) = \frac{f_0}{2h^2}\bigl[(t - t_1)^2 - h(t - t_1)\bigr] - \frac{f_1}{h^2}\bigl[(t - t_0)^2 - 2h(t - t_0)\bigr] + \frac{f_2}{2h^2}\bigl[(t - t_0)^2 - h(t - t_0)\bigr]
$$

Calculando la antiderivada:

$$
\int P_2(t)\,dt = \frac{f_0}{2h^2}\left[\frac{(t - t_1)^3}{3} - \frac{h(t - t_1)^2}{2}\right] - \frac{f_1}{h^2}\left[\frac{(t - t_0)^3}{3} - \frac{2h(t - t_0)^2}{2}\right] + \frac{f_2}{2h^2}\left[\frac{(t - t_0)^3}{3} - \frac{h(t - t_0)^2}{2}\right] + C
$$

A diferencia de Adams-Bashforth, ahora la integral definida se evalúa sobre $[t_1, t_2]$, donde $t_2 - t_1 = h$, $t_1 - t_1 = 0$, $t_2 - t_0 = 2h$ y $t_1 - t_0 = h$:

$$
\begin{aligned}
\int_{t_1}^{t_2} P_2(t)\,dt &= \frac{f_0}{2h^2}\left[\frac{h^3}{3} - \frac{h^3}{2}\right] - \frac{f_1}{h^2}\left[\frac{8h^3}{3} - 4h^3 - \frac{h^3}{3} + h^3\right] + \frac{f_2}{2h^2}\left[\frac{8h^3}{3} - \frac{4h^3}{2} - \frac{h^3}{3} + \frac{h^3}{2}\right] \\[6pt]
&= -\frac{1}{12}h f_0 + \frac{2}{3}h f_1 + \frac{5}{12}h f_2 = \frac{h}{12}\bigl[5f_2 + 8f_1 - f_0\bigr]
\end{aligned}
$$

Por lo tanto, $w_2 = w_1 + \frac{h}{12}[5f(t_2, w_2) + 8f(t_1, w_1) - f(t_0, w_0)]$, y en forma general para todo $i \ge 1$:

$$
w_{i+1} = w_i + \frac{h}{12}\bigl[5f(t_{i+1}, w_{i+1}) + 8f(t_i, w_i) - f(t_{i-1}, w_{i-1})\bigr]
$$

---

## Deducción para 3 pasos ($m = 3$, orden $O(h^4)$)

Considerando los valores iniciales $(t_0, w_0)$, $(t_1, w_1)$, $(t_2, w_2)$ y el nodo futuro $(t_3, f_3)$ con $f_3 = f(t_3, w_3)$, se construye el **polinomio cúbico de Lagrange** $P_3(t)$ sobre $\{t_0, t_1, t_2, t_3\}$ y se integra en $[t_2, t_3]$:

$$
y(t_3) - y(t_2) \approx \int_{t_2}^{t_3} P_3(t)\,dt = \sum_{j=0}^{3} f_j \int_{t_2}^{t_3} L_j(t)\,dt
$$

Para simplificar el cálculo, introducimos la variable adimensional $s = \frac{t - t_2}{h}$ (de modo que $t = t_2 + sh$ y $dt = h\,ds$). Los nodos quedan transformados en $s_0 = -2$, $s_1 = -1$, $s_2 = 0$, $s_3 = 1$, y el intervalo $[t_2, t_3]$ pasa a ser $[0, 1]$:

$$
\int_{t_2}^{t_3} L_j(t)\,dt = h \int_0^1 \tilde{L}_j(s)\,ds
$$

Calculando cada polinomio base $\tilde{L}_j(s) = \prod_{k \ne j} \frac{s - s_k}{s_j - s_k}$ y su integral en $[0, 1]$:

* **Para $j = 0$ ($s_0 = -2$):**
  $$
  \tilde{L}_0(s) = \frac{(s + 1)s(s - 1)}{(-2 + 1)(-2)(-2 - 1)} = -\frac{s^3}{6} + \frac{s}{6} \implies \int_0^1 \tilde{L}_0(s)\,ds = \left[-\frac{s^4}{24} + \frac{s^2}{12}\right]_0^1 = \frac{1}{24}
  $$
* **Para $j = 1$ ($s_1 = -1$):**
  $$
  \tilde{L}_1(s) = \frac{(s + 2)s(s - 1)}{(-1 + 2)(-1)(-1 - 1)} = \frac{s^3}{2} + \frac{s^2}{2} - s \implies \int_0^1 \tilde{L}_1(s)\,ds = \left[\frac{s^4}{8} + \frac{s^3}{6} - \frac{s^2}{2}\right]_0^1 = -\frac{5}{24}
  $$
* **Para $j = 2$ ($s_2 = 0$):**
  $$
  \tilde{L}_2(s) = \frac{(s + 2)(s + 1)(s - 1)}{(2)(1)(-1)} = -\frac{s^3}{2} - s^2 + \frac{s}{2} + 1 \implies \int_0^1 \tilde{L}_2(s)\,ds = \left[-\frac{s^4}{8} - \frac{s^3}{3} + \frac{s^2}{4} + s\right]_0^1 = \frac{19}{24}
  $$
* **Para $j = 3$ ($s_3 = 1$):**
  $$
  \tilde{L}_3(s) = \frac{(s + 2)(s + 1)s}{(3)(2)(1)} = \frac{s^3}{6} + \frac{s^2}{2} + \frac{s}{3} \implies \int_0^1 \tilde{L}_3(s)\,ds = \left[\frac{s^4}{24} + \frac{s^3}{6} + \frac{s^2}{6}\right]_0^1 = \frac{3}{8} = \frac{9}{24}
  $$

Sumando los cuatro términos, se obtiene $w_3 = w_2 + \frac{h}{24}[9f_3 + 19f_2 - 5f_1 + f_0]$, y en general para $i \ge 2$:

$$
w_{i+1} = w_i + \frac{h}{24}\bigl[9f(t_{i+1}, w_{i+1}) + 19f(t_i, w_i) - 5f(t_{i-1}, w_{i-1}) + f(t_{i-2}, w_{i-2})\bigr]
$$

---

## Esquema Predictor–Corrector (AB + AM)

Cuando $f(t, y)$ es no lineal en $y$, la ecuación implícita de Adams-Moulton no puede despejarse algebraicamente para $w_{i+1}$. Para conservar la ventaja de precisión de Adams-Moulton sin iterar métodos de punto fijo ni Newton en cada paso, se acopla con un método explícito de Adams-Bashforth del **mismo orden**:

### Esquema principal de orden $O(h^4)$: Predictor AB4 + Corrector AM3

Este es el esquema clásico de Burden y Faires (y la configuración por defecto `pasos_m = 3` en `edos/adams_moulton.py`):

1. **Arranque:** A partir de $w_0 = \alpha_0$, se calculan $w_1, w_2, w_3$ mediante **RK4** y se evalúan $f_0, f_1, f_2, f_3$.
2. **Bucle ($i = 3, 4, \dots, n - 1$):**
   * **Predecir (AB4):**
     $$
     w_{i+1}^{(p)} = w_i + \frac{h}{24}\bigl[55f_i - 59f_{i-1} + 37f_{i-2} - 9f_{i-3}\bigr]
     $$
   * **Evaluar:** $f_{i+1}^{(p)} = f\bigl(t_{i+1}, w_{i+1}^{(p)}\bigr)$
   * **Corregir (AM3):**
     $$
     w_{i+1} = w_i + \frac{h}{24}\bigl[9f_{i+1}^{(p)} + 19f_i - 5f_{i-1} + f_{i-2}\bigr]
     $$
   * **Evaluar:** $f_{i+1} = f(t_{i+1}, w_{i+1})$

> **Observación (Esquema alternativo de orden $O(h^3)$: Predictor AB3 + Corrector AM2):** Para usar Adams-Moulton de $2$ pasos manteniendo el orden $O(h^3)$ en ambas etapas, se generan $w_1, w_2$ con **RK4**, se predice $w_{i+1}^{(p)}$ con **AB3** ($w_i + \frac{h}{12}[23f_i - 16f_{i-1} + 5f_{i-2}]$) y se corrige con **AM2** ($w_i + \frac{h}{12}[5f(t_{i+1}, w_{i+1}^{(p)}) + 8f_i - f_{i-1}]$) para $i \ge 2$. (Si solo se arrancara con $w_0, w_1$ usando AB2 como predictor, el predictor sería $O(h^2)$ frente a un corrector $O(h^3)$.)

---

## Análisis de error: comparación con Adams-Bashforth

Al comparar los términos del error local de truncamiento $\tau_{i+1}(h)$ para esquemas del mismo orden global, se aprecia la superioridad numérica de Adams-Moulton:

| Orden | Método explícito (AB) | Error local AB | Método implícito (AM) | Error local AM | Razón de coeficientes |
| :---: | :--- | :---: | :--- | :---: | :---: |
| $O(h^3)$ | **AB3** ($3$ pasos) | $+\dfrac{3}{8}h^3 y^{(4)}(\xi_i)$ | **AM2** ($2$ pasos) | $-\dfrac{1}{24}h^3 y^{(4)}(\tilde{\xi}_i)$ | $9\times$ menor en AM2 |
| $O(h^4)$ | **AB4** ($4$ pasos) | $+\dfrac{251}{720}h^4 y^{(5)}(\xi_i)$ | **AM3** ($3$ pasos) | $-\dfrac{19}{720}h^4 y^{(5)}(\tilde{\xi}_i)$ | $\approx 13.2\times$ menor en AM3 |

En costo computacional, el esquema Predictor–Corrector PECE requiere **$2$ evaluaciones de $f$ por paso** (la mitad que RK4), logrando un error global sustancialmente menor que Adams-Bashforth explícito y una mejor estabilidad numérica.

---

## Ejemplo desarrollado (Esquema AB4 + AM3)

Resolver el mismo PVI mediante el esquema **Predictor–Corrector AB4 + AM3 ($O(h^4)$)**:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5, \qquad h = 0.2 \;\;(n = 10)
$$

* **Solución analítica exacta:** $y(t) = (t + 1)^2 - 0.5e^t$.

### 1. Arranque con RK4 ($i = 0, 1, 2, 3$)

Los valores iniciales coinciden con los del método RK4:

$$
\begin{aligned}
w_0 &= 0.500000, & f_0 &= 1.500000 \\
w_1 &= 0.829293, & f_1 &= 1.789293 \\
w_2 &= 1.214076, & f_2 &= 2.054076 \\
w_3 &= 1.648922, & f_3 &= 2.288922
\end{aligned}
$$

### 2. Primeras iteraciones Predictor–Corrector

* **Paso $i = 3$ ($t_4 = 0.8$):**
  1. *Predicción (AB4):*
     $$
     w_4^{(p)} \approx 1.648922 + \frac{0.2}{24}\bigl[55(2.288922) - 59(2.054076) + 37(1.789293) - 9(1.500000)\bigr] \approx 2.127289
     $$
  2. *Evaluación:*
     $$
     f_4^{(p)} = f(0.8, 2.127289) = 2.127289 - 0.8^2 + 1 = 2.487289
     $$
  3. *Corrección (AM3):*
     $$
     \begin{aligned}
     w_4 &\approx 1.648922 + \frac{0.2}{24}\bigl[9(2.487289) + 19(2.288922) - 5(2.054076) + 1.789293\bigr] \\
     &\approx 1.648922 + 0.478284 = 2.127206
     \end{aligned}
     $$
  4. *Evaluación final:* $f_4 = f(0.8, 2.127206) = 2.487206$.

* **Paso $i = 4$ ($t_5 = 1.0$):**
  1. *Predicción (AB4):*
     $$
     w_5^{(p)} \approx 2.127206 + \frac{0.2}{24}\bigl[55(2.487206) - 59(2.288922) + 37(2.054076) - 9(1.789293)\bigr] \approx 2.640931
     $$
  2. *Evaluación:* $f_5^{(p)} = 2.640931 - 1.0^2 + 1 = 2.640931$.
  3. *Corrección (AM3):*
     $$
     w_5 \approx 2.127206 + \frac{0.2}{24}\bigl[9(2.640931) + 19(2.487206) - 5(2.288922) + 2.054076\bigr] \approx 2.640829
     $$

### 3. Tabla completa de resultados ($h = 0.2$, $n = 10$)

| $i$ | $t_i$ | Predictor $w_i^{(p)}$ | Corrector $w_i$ | Solución exacta $y(t_i)$ | Error absoluto | Origen |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | — | $0.500000$ | $0.500000$ | $0.000000$ | Inicial |
| $1$ | $0.2$ | — | $0.829293$ | $0.829299$ | $5.29 \times 10^{-6}$ | RK4 |
| $2$ | $0.4$ | — | $1.214076$ | $1.214088$ | $1.14 \times 10^{-5}$ | RK4 |
| $3$ | $0.6$ | — | $1.648922$ | $1.648941$ | $1.86 \times 10^{-5}$ | RK4 |
| $4$ | $0.8$ | $2.127289$ | $2.127206$ | $2.127230$ | $2.39 \times 10^{-5}$ | Predictor-Corrector |
| $5$ | $1.0$ | $2.640931$ | $2.640829$ | $2.640859$ | $3.05 \times 10^{-5}$ | Predictor-Corrector |
| $6$ | $1.2$ | $3.180028$ | $3.179903$ | $3.179942$ | $3.89 \times 10^{-5}$ | Predictor-Corrector |
| $7$ | $1.4$ | $3.732503$ | $3.732350$ | $3.732400$ | $4.95 \times 10^{-5}$ | Predictor-Corrector |
| $8$ | $1.6$ | $4.283607$ | $4.283421$ | $4.283484$ | $6.30 \times 10^{-5}$ | Predictor-Corrector |
| $9$ | $1.8$ | $4.815324$ | $4.815096$ | $4.815176$ | $7.99 \times 10^{-5}$ | Predictor-Corrector |
| $10$ | $2.0$ | $5.305649$ | $5.305371$ | $5.305472$ | $1.01 \times 10^{-4}$ | Predictor-Corrector |

Al llegar a $t = 2.0$, el error absoluto final de Adams-Moulton Predictor–Corrector (AB4 + AM3) es $\lvert y(2.0) - w_{10}\rvert \approx 1.01 \times 10^{-4}$, esto es, **aproximadamente $20$ veces menor** que el obtenido con Adams-Bashforth explícito de $4$ pasos ($2.04 \times 10^{-3}$) sobre la misma malla.

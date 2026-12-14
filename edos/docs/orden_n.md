# EDOs de Orden $n$ y Sistemas de Ecuaciones Diferenciales

Numerosos fenómenos físicos, mecánicos y de ingeniería se formulan naturalmente mediante ecuaciones diferenciales ordinarias (EDOs) de orden superior al primero, como la segunda ley de Newton o el movimiento de un péndulo simple $\theta'' + \frac{g}{L}\sin\theta = 0$, que carece de solución analítica elemental.

Aunque los métodos numéricos estudiados (Euler, Runge-Kutta, etc.) se diseñaron originalmente para ecuaciones de primer orden, **cualquier EDO explícita de orden $n$ puede transformarse en un sistema equivalente de $n$ ecuaciones de primer orden**. Al expresar dicho sistema en forma vectorial, los mismos algoritmos de primer orden se aplican directamente componente a componente.

---

## Reducción de una EDO de orden $n$ a un sistema de primer orden

Considérese un problema de valor inicial (PVI) de orden $n$ en $[a, b]$:

$$
y^{(n)} = F\!\left(t, y, y', \dots, y^{(n-1)}\right), \qquad y(a) = \alpha_1,\;\; y'(a) = \alpha_2,\;\; \dots,\;\; y^{(n-1)}(a) = \alpha_n
$$

Introduciendo el vector de estado $\mathbf{u}(t) = \bigl(u_1(t), u_2(t), \dots, u_n(t)\bigr)^T \in \mathbb{R}^n$ definido mediante:

$$
u_1 = y, \qquad u_2 = y', \qquad u_3 = y'', \qquad \dots, \qquad u_n = y^{(n-1)}
$$

la derivada de cada componente es simplemente la componente siguiente, excepto la última, que se obtiene despejando $y^{(n)}$ de la EDO original:

$$
\begin{cases}
u_1' = u_2 \\
u_2' = u_3 \\
\;\;\vdots \\
u_{n-1}' = u_n \\
u_n' = F(t, u_1, u_2, \dots, u_n)
\end{cases}
\qquad \text{con } \mathbf{u}(a) = \begin{pmatrix} \alpha_1 \\ \alpha_2 \\ \vdots \\ \alpha_n \end{pmatrix}
$$

En notación compacta, el problema adopta la forma vectorial estándar de primer orden:

$$
\mathbf{u}'(t) = \mathbf{f}(t, \mathbf{u}), \qquad \mathbf{u}(a) = \boldsymbol{\alpha}
$$

Esta misma formulación abarca **sistemas acoplados generales** de $m$ EDOs de primer orden (como modelos depredador-presa o circuitos RLC), sin necesidad de provenir de una sola ecuación escalar de orden $n$.

---

## Formulación vectorial con Euler y RK4

Dividiendo $[a, b]$ en $N$ subintervalos uniformes de tamaño $h = \frac{b - a}{N}$ con nodos $t_i = a + i h$ ($i = 0, 1, \dots, N$), cada aproximación $\mathbf{w}_i = (w_{1,i}, w_{2,i}, \dots, w_{n,i})^T \approx \mathbf{u}(t_i)$ parte de $\mathbf{w}_0 = \boldsymbol{\alpha}$.

### Método de Euler vectorial (orden $O(h)$)

$$
\mathbf{w}_{i+1} = \mathbf{w}_i + h\,\mathbf{f}(t_i, \mathbf{w}_i), \qquad i = 0, 1, \dots, N - 1
$$

### Método de RK4 vectorial (orden $O(h^4)$)

En cada paso se calculan cuatro vectores de incremento $\mathbf{k}_1, \mathbf{k}_2, \mathbf{k}_3, \mathbf{k}_4 \in \mathbb{R}^n$:

$$
\begin{aligned}
\mathbf{k}_1 &= h\,\mathbf{f}(t_i, \mathbf{w}_i) \\
\mathbf{k}_2 &= h\,\mathbf{f}\!\left(t_i + \frac{h}{2},\; \mathbf{w}_i + \frac{1}{2}\mathbf{k}_1\right) \\
\mathbf{k}_3 &= h\,\mathbf{f}\!\left(t_i + \frac{h}{2},\; \mathbf{w}_i + \frac{1}{2}\mathbf{k}_2\right) \\
\mathbf{k}_4 &= h\,\mathbf{f}(t_i + h,\; \mathbf{w}_i + \mathbf{k}_3)
\end{aligned}
$$

y el estado se actualiza simultáneamente mediante el promedio ponderado:

$$
\mathbf{w}_{i+1} = \mathbf{w}_i + \frac{1}{6}\bigl(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4\bigr)
$$

> **Observación:** Es indispensable evaluar **todas las componentes** de $\mathbf{k}_j$ antes de pasar al cálculo de $\mathbf{k}_{j+1}$. Si se actualizara $w_{1,i}$ antes de evaluar $f_2$, las etapas intermedias quedarían desacopladas temporalmente y el método perdería su orden de precisión $O(h^4)$.

---

## Plano fase y análisis de error

### Interpretación en el plano fase (orden $2$)

Para una EDO de segundo orden ($n = 2$), el vector de estado $\mathbf{u}(t) = (u_1(t), u_2(t))^T = (y(t), y'(t))^T$ representa posición y velocidad. La gráfica paramétrica de $u_2$ frente a $u_1$ se denomina **plano fase**:

* En sistemas autónomos (sin dependencia explícita de $t$), los **puntos de equilibrio** satisfacen $\mathbf{f}(\mathbf{u}^*) = \mathbf{0}$, es decir, $u_2 = 0$ y $F(u_1, 0) = 0$ (como en el péndulo y el oscilador armónico).
* En sistemas conservativos no amortiguados (como el péndulo ideal o el oscilador armónico), las soluciones exactas describen **órbitas cerradas** en torno al equilibrio estable.
* En sistemas disipativos (con amortiguamiento), las trayectorias forman **espirales** que convergen hacia el equilibrio.

### Análisis de error

Si $\mathbf{f}(t, \mathbf{u})$ satisface una condición de Lipschitz en $\mathbf{u}$ respecto a una norma vectorial $\|\cdot\|$, las cotas de error de los métodos escalares se extienden íntegramente al caso vectorial:

* **Euler vectorial** conserva error local de truncamiento $O(h)$ y error global $\|\mathbf{u}(t_i) - \mathbf{w}_i\| = O(h)$. En sistemas oscilatorios tiende a inyectar energía artificial, haciendo que las órbitas en el plano fase crezcan hacia afuera en lugar de cerrarse.
* **RK4 vectorial** conserva error global $\|\mathbf{u}(t_i) - \mathbf{w}_i\| = O(h^4)$ componente a componente, reproduciendo con alta fidelidad la amplitud, la fase y las trayectorias cerradas para pasos $h$ moderados.

---

## Ejemplos desarrollados

### Ejemplo 1: Péndulo simple no lineal

Considérese la ecuación del péndulo sin amortiguamiento (`.xopp` págs. 1 y 6, y valores por defecto en `edos/orden_n.py`):

$$
\theta'' = -\frac{g}{L}\sin\theta, \qquad \frac{g}{L} = 9.81\text{ s}^{-2}, \qquad \theta(0) = 0.5\text{ rad}, \qquad \theta'(0) = 0\text{ rad/s}
$$

sobre $[0, 0.5]$ con paso $h = 0.1$ ($N = 5$).

1. **Reducción a sistema de primer orden:**
   Definiendo $u_1 = \theta$ y $u_2 = \theta' = \omega$:
   $$
   \mathbf{u}' = \begin{pmatrix} u_1' \\ u_2' \end{pmatrix} = \begin{pmatrix} u_2 \\ -9.81\sin(u_1) \end{pmatrix} = \mathbf{f}(t, \mathbf{u}), \qquad \mathbf{w}_0 = \begin{pmatrix} 0.5 \\ 0 \end{pmatrix}
   $$

2. **Primer paso detallado con RK4 vectorial ($i = 0$, $t_0 = 0 \to t_1 = 0.1$):**
   * **Etapa $\mathbf{k}_1$:**
     $$
     \mathbf{k}_1 = 0.1\,\mathbf{f}\!\left(0, \begin{pmatrix} 0.5 \\ 0 \end{pmatrix}\right) = 0.1 \begin{pmatrix} 0 \\ -9.81\sin(0.5) \end{pmatrix} = \begin{pmatrix} 0.000000 \\ -0.470316 \end{pmatrix}
     $$
   * **Etapa $\mathbf{k}_2$:** Evaluada en $\mathbf{w}_0 + \frac{1}{2}\mathbf{k}_1 = (0.5,\; -0.235158)^T$:
     $$
     \mathbf{k}_2 = 0.1 \begin{pmatrix} -0.235158 \\ -9.81\sin(0.5) \end{pmatrix} = \begin{pmatrix} -0.023516 \\ -0.470316 \end{pmatrix}
     $$
   * **Etapa $\mathbf{k}_3$:** Evaluada en $\mathbf{w}_0 + \frac{1}{2}\mathbf{k}_2 = (0.488242,\; -0.235158)^T$:
     $$
     \mathbf{k}_3 = 0.1 \begin{pmatrix} -0.235158 \\ -9.81\sin(0.488242) \end{pmatrix} = \begin{pmatrix} -0.023516 \\ -0.460162 \end{pmatrix}
     $$
   * **Etapa $\mathbf{k}_4$:** Evaluada en $\mathbf{w}_0 + \mathbf{k}_3 = (0.476484,\; -0.460162)^T$:
     $$
     \mathbf{k}_4 = 0.1 \begin{pmatrix} -0.460162 \\ -9.81\sin(0.476484) \end{pmatrix} = \begin{pmatrix} -0.046016 \\ -0.449943 \end{pmatrix}
     $$
   * **Actualización $\mathbf{w}_1$:**
     $$
     \mathbf{w}_1 = \begin{pmatrix} 0.5 \\ 0 \end{pmatrix} + \frac{1}{6}\left[\begin{pmatrix} 0.000000 \\ -0.470316 \end{pmatrix} + 2\begin{pmatrix} -0.023516 \\ -0.470316 \end{pmatrix} + 2\begin{pmatrix} -0.023516 \\ -0.460162 \end{pmatrix} + \begin{pmatrix} -0.046016 \\ -0.449943 \end{pmatrix}\right] = \begin{pmatrix} 0.476653 \\ -0.463536 \end{pmatrix}
     $$

3. **Comparación Euler vectorial vs RK4 vectorial ($t = 0.0 \dots 0.5$):**

| $i$ | $t_i$ | $\theta_i$ (Euler) | $\omega_i$ (Euler) | $\theta_i$ (RK4) | $\omega_i$ (RK4) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | $0.500000$ | $0.000000$ | $0.500000$ | $0.000000$ |
| $1$ | $0.1$ | $0.500000$ | $-0.470316$ | $0.476653$ | $-0.463536$ |
| $2$ | $0.2$ | $0.452968$ | $-0.940633$ | $0.408638$ | $-0.886742$ |
| $3$ | $0.3$ | $0.358905$ | $-1.369954$ | $0.301966$ | $-1.230451$ |
| $4$ | $0.4$ | $0.221910$ | $-1.714530$ | $0.166387$ | $-1.459713$ |
| $5$ | $0.5$ | $0.050457$ | $-1.930441$ | $0.014724$ | $-1.549055$ |

Obsérvese cómo Euler mantiene erróneamente $\theta_1 = 0.500000$ en el primer paso (porque $\omega_0 = 0$) y sobreestima significativamente la magnitud de la velocidad angular para $t = 0.5$ ($-1.930441$ frente a $-1.549055$ en RK4).

---

### Ejemplo 2: Verificación con solución exacta ($y'' + 4y = 0$)

Para contrastar la precisión de ambos métodos frente a una solución cerrada, considérese el oscilador armónico:

$$
y'' + 4y = 0, \qquad y(0) = 1, \qquad y'(0) = 0, \qquad 0 \le t \le 1, \qquad h = 0.25 \;\;(N = 4)
$$

* **Solución analítica exacta:**
  $$
  y(t) = \cos(2t), \qquad y'(t) = -2\sin(2t)
  $$

1. **Sistema de primer orden:**
   Con $u_1 = y$ y $u_2 = y'$:
   $$
   \mathbf{u}' = \begin{pmatrix} u_2 \\ -4 u_1 \end{pmatrix}, \qquad \mathbf{w}_0 = \begin{pmatrix} 1 \\ 0 \end{pmatrix}
   $$

2. **Primer paso con RK4 vectorial ($t_0 = 0 \to t_1 = 0.25$):**
   $$
   \mathbf{k}_1 = \begin{pmatrix} 0.000000 \\ -1.000000 \end{pmatrix}, \quad
   \mathbf{k}_2 = \begin{pmatrix} -0.125000 \\ -1.000000 \end{pmatrix}, \quad
   \mathbf{k}_3 = \begin{pmatrix} -0.125000 \\ -0.937500 \end{pmatrix}, \quad
   \mathbf{k}_4 = \begin{pmatrix} -0.234375 \\ -0.875000 \end{pmatrix}
   $$
   $$
   \mathbf{w}_1 = \begin{pmatrix} 1 \\ 0 \end{pmatrix} + \frac{1}{6}(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4) = \begin{pmatrix} 0.877604 \\ -0.958333 \end{pmatrix}
   $$

3. **Tabla comparativa de errores en $[0, 1]$ ($h = 0.25$):**

| $t_i$ | Exacta $y(t_i)$ | Exacta $y'(t_i)$ | $w_{1,i}$ (RK4) | Error en $y$ (RK4) | $w_{2,i}$ (RK4) | Error en $y'$ (RK4) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.00$ | $1.000000$ | $0.000000$ | $1.000000$ | $0.000000$ | $0.000000$ | $0.000000$ |
| $0.25$ | $0.877583$ | $-0.958851$ | $0.877604$ | $2.16 \times 10^{-5}$ | $-0.958333$ | $5.18 \times 10^{-4}$ |
| $0.50$ | $0.540302$ | $-1.682942$ | $0.540588$ | $2.86 \times 10^{-4}$ | $-1.682075$ | $8.67 \times 10^{-4}$ |
| $0.75$ | $0.070737$ | $-1.994990$ | $0.071426$ | $6.88 \times 10^{-4}$ | $-1.994260$ | $7.30 \times 10^{-4}$ |
| $1.00$ | $-0.416147$ | $-1.818595$ | $-0.415108$ | $1.04 \times 10^{-3}$ | $-1.818620$ | $2.52 \times 10^{-5}$ |

A título comparativo, aplicando **Euler vectorial** con el mismo paso $h = 0.25$ se obtiene en $t = 1.00$ la aproximación $w_{1,4} = -0.437500$ (error $\approx 2.14 \times 10^{-2}$) y $w_{2,4} = -3.000000$ (error $\approx 1.18$), lo que evidencia la enorme ventaja de RK4 en precisión y estabilidad para sistemas oscilatorios.

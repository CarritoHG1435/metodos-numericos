# Método de Runge-Kutta Clásico de Orden 4 (RK4)

El **método de Runge-Kutta clásico de orden 4 (RK4)** es el integrador de un paso y tamaño de paso fijo más utilizado en la práctica científica y de ingeniería. Combina cuatro evaluaciones de la función pendiente $f(t, y)$ por cada paso para igualar la precisión del desarrollo de Taylor de orden $4$, logrando un error local de truncamiento y un error global de orden $O(h^4)$ sin requerir derivadas parciales analíticas.

---

## Planteamiento del PVI y fórmulas del método

Dado el problema de valor inicial (PVI):

$$
y'(t) = f(t, y), \qquad a \le t \le b, \qquad y(a) = \alpha_0
$$

se particiona $[a, b]$ en $n$ subintervalos uniformes de tamaño $h = \dfrac{b - a}{n}$ con nodos $t_i = a + i h$ ($i = 0, 1, \dots, n$). El método **RK4 clásico** avanza desde $w_0 = \alpha_0$ mediante:

$$
w_{i+1} = w_i + \frac{1}{6}(k_1 + 2k_2 + 2k_3 + k_4), \qquad i = 0, 1, \dots, n - 1
$$

donde los cuatro incrementos $k_1, k_2, k_3, k_4$ se calculan secuencialmente como:

$$
\begin{aligned}
k_1 &= h\,f(t_i,\; w_i) \\
k_2 &= h\,f\!\left(t_i + \frac{h}{2},\; w_i + \frac{1}{2}k_1\right) \\
k_3 &= h\,f\!\left(t_i + \frac{h}{2},\; w_i + \frac{1}{2}k_2\right) \\
k_4 &= h\,f(t_i + h,\; w_i + k_3)
\end{aligned}
$$

*(De forma equivalente, si se definen las pendientes $\tilde{k}_j = k_j / h$, la fórmula se escribe $w_{i+1} = w_i + \frac{h}{6}(\tilde{k}_1 + 2\tilde{k}_2 + 2\tilde{k}_3 + \tilde{k}_4)$.)*

---

## Interpretación geométrica y relación con Simpson 1/3

Cada etapa de RK4 aporta una estimación del incremento $h\,y'$ en distintos puntos del subintervalo $[t_i, t_i + h]$:

1. **$k_1$ (extremo izquierdo $t_i$):** Utiliza la pendiente inicial en $(t_i, w_i)$, equivalente a un paso predictor de Euler.
2. **$k_2$ (punto medio $t_i + h/2$, primera estimación):** Evalúa la pendiente en el punto medio tras avanzar la mitad del intervalo usando $k_1$.
3. **$k_3$ (punto medio $t_i + h/2$, estimación corregida):** Vuelve a evaluar la pendiente en el punto medio, pero corrigiendo la ordenada con $\frac{1}{2}k_2$ en lugar de $\frac{1}{2}k_1$.
4. **$k_4$ (extremo derecho $t_i + h$):** Estima la pendiente al final del subintervalo avanzando un paso completo desde $w_i$ con el incremento corregido $k_3$.

Finalmente, se toma un **promedio ponderado** de los cuatro incrementos con pesos $\left(\frac{1}{6}, \frac{2}{6}, \frac{2}{6}, \frac{1}{6}\right)$, otorgando doble peso a las dos estimaciones centradas en el punto medio.

### Conexión con la Regla de Simpson 1/3

Cuando $f(t, y) = g(t)$ depende solo de $t$, las dos evaluaciones en el punto medio coinciden:

$$
k_1 = h\,g(t_i), \qquad k_2 = k_3 = h\,g\!\left(t_i + \frac{h}{2}\right), \qquad k_4 = h\,g(t_i + h)
$$

Al sustituir en la fórmula de avance se obtiene:

$$
w_{i+1} = w_i + \frac{h}{6}\left[g(t_i) + 4g\!\left(t_i + \frac{h}{2}\right) + g(t_i + h)\right]
$$

que es exactamente la **Regla de Simpson 1/3 simple** aplicada en $[t_i, t_i + h]$ (con subpaso $h/2$). De hecho, la ponderación $(1, 2, 2, 1)/6$ de RK4 generaliza directamente los pesos $(1, 4, 1)/6$ de Simpson 1/3 al caso en que $f$ depende también de $y$.

---

## Análisis de error y consideraciones prácticas

* **Error local de truncamiento:**
  $$
  \tau_{i+1}(h) = \frac{y(t_{i+1}) - y(t_i)}{h} - \frac{1}{6h}(k_1 + 2k_2 + 2k_3 + k_4) = O(h^4)
  $$
  lo que implica un error por paso de orden $O(h^5)$.
* **Error global:** Bajo suavidad suficiente ($f \in C^4$) y condición de Lipschitz en $y$, el error acumulado en $[a, b]$ es de orden $O(h^4)$: reducir $h$ a la mitad disminuye el error global aproximadamente por un factor de $2^4 = 16$.
* **Equilibrio entre costo y precisión:** RK4 requiere **$4$ evaluaciones de $f$ por paso**. Para órdenes $p \ge 5$, la barrera de Butcher obliga a usar al menos $6$ etapas ($p + 1$ o más evaluaciones), por lo que orden $4$ en $4$ etapas representa el punto óptimo clásico entre costo y precisión para paso fijo.
* **Uso como inicializador de métodos multipaso:** Gracias a su alta exactitud con paso fijo, RK4 es el método estándar para generar los valores de arranque $w_1, \dots, w_{m-1}$ requeridos por los métodos multipaso **Adams-Bashforth** y **Adams-Moulton**.
* **Extensión a sistemas y EDOs de orden superior:** Las cuatro fórmulas se extienden sin cambios a sistemas vectoriales $\mathbf{u}' = \mathbf{f}(t, \mathbf{u})$ —como el modelo del péndulo $\theta'' = -\frac{g}{L}\sin\theta$ expresado mediante $\theta' = \omega$ y $\omega' = -\frac{g}{L}\sin\theta$—, siempre evaluando por completo cada vector $\mathbf{k}_j$ antes de calcular $\mathbf{k}_{j+1}$ (véase el apunte de EDOs de orden $n$).

---

## Ejemplo desarrollado

Aproximar la solución del problema de valor inicial:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5
$$

mediante el método RK4 clásico con $n = 10$ subintervalos ($h = \dfrac{2 - 0}{10} = 0.2$). La solución analítica exacta es $y(t) = (t + 1)^2 - 0.5e^t$, con valor terminal $y(2) = 9 - 0.5e^2 \approx 5.305472$.

### Cálculos paso a paso (primeras dos iteraciones)

**Paso $i = 0$ ($t_0 = 0.0$, $w_0 = 0.5$):**

$$
\begin{aligned}
k_1 &= 0.2\,f(0.0,\; 0.5) = 0.2(0.5 - 0 + 1) = 0.300000 \\
k_2 &= 0.2\,f(0.1,\; 0.5 + 0.15) = 0.2(0.65 - 0.01 + 1) = 0.328000 \\
k_3 &= 0.2\,f(0.1,\; 0.5 + 0.164) = 0.2(0.664 - 0.01 + 1) = 0.330800 \\
k_4 &= 0.2\,f(0.2,\; 0.5 + 0.3308) = 0.2(0.8308 - 0.04 + 1) = 0.358160 \\
w_1 &= 0.5 + \frac{1}{6}\bigl[0.300000 + 2(0.328000) + 2(0.330800) + 0.358160\bigr] \approx 0.829293
\end{aligned}
$$

Comparando con el valor exacto $y(0.2) \approx 0.829299$, el error en el primer paso es apenas $5.288 \times 10^{-6}$ (casi $19$ veces menor que el obtenido con RK3 en el mismo paso).

**Paso $i = 1$ ($t_1 = 0.2$, $w_1 = 0.829293$):**

$$
\begin{aligned}
k_1 &= 0.2\,f(0.2,\; 0.829293) \approx 0.357859 \\
k_2 &= 0.2\,f(0.3,\; 0.829293 + 0.178929) \approx 0.383645 \\
k_3 &= 0.2\,f(0.3,\; 0.829293 + 0.191822) \approx 0.386223 \\
k_4 &= 0.2\,f(0.4,\; 0.829293 + 0.386223) \approx 0.411103 \\
w_2 &= 0.829293 + \frac{1}{6}\bigl[0.357859 + 2(0.383645) + 2(0.386223) + 0.411103\bigr] \approx 1.214076
\end{aligned}
$$

### Tabla completa de resultados ($h = 0.2$, $n = 10$)

| $i$ | $t_i$ | $w_i$ | $k_1$ | $k_2$ | $k_3$ | $k_4$ | $y(t_i)$ exacta | Error absoluto |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | $0.500000$ | $0.300000$ | $0.328000$ | $0.330800$ | $0.358160$ | $0.500000$ | $0$ |
| $1$ | $0.2$ | $0.829293$ | $0.357859$ | $0.383645$ | $0.386223$ | $0.411103$ | $0.829299$ | $5.288 \times 10^{-6}$ |
| $2$ | $0.4$ | $1.214076$ | $0.410815$ | $0.433897$ | $0.436205$ | $0.458056$ | $1.214088$ | $1.144 \times 10^{-5}$ |
| $3$ | $0.6$ | $1.648922$ | $0.457784$ | $0.477563$ | $0.479541$ | $0.497693$ | $1.648941$ | $1.858 \times 10^{-5}$ |
| $4$ | $0.8$ | $2.127203$ | $0.497441$ | $0.513185$ | $0.514759$ | $0.528392$ | $2.127230$ | $2.685 \times 10^{-5}$ |
| $5$ | $1.0$ | $2.640823$ | $0.528165$ | $0.538981$ | $0.540063$ | $0.548177$ | $2.640859$ | $3.639 \times 10^{-5}$ |
| $6$ | $1.2$ | $3.179894$ | $0.547979$ | $0.552777$ | $0.553257$ | $0.554630$ | $3.179942$ | $4.737 \times 10^{-5}$ |
| $7$ | $1.4$ | $3.732340$ | $0.554468$ | $0.551915$ | $0.551659$ | $0.544800$ | $3.732400$ | $5.994 \times 10^{-5}$ |
| $8$ | $1.6$ | $4.283409$ | $0.544682$ | $0.533150$ | $0.531997$ | $0.515081$ | $4.283484$ | $7.429 \times 10^{-5}$ |
| $9$ | $1.8$ | $4.815086$ | $0.515017$ | $0.492519$ | $0.490269$ | $0.461071$ | $4.815176$ | $9.057 \times 10^{-5}$ |
| $10$ | $2.0$ | **$5.305363$** | — | — | — | — | **$5.305472$** | **$1.089 \times 10^{-4}$** |

> **Observación:** Al término del intervalo en $t_{10} = 2.0$, RK4 alcanza $w_{10} = 5.305363$ con error absoluto $\lvert y(2) - w_{10} \rvert \approx 1.089 \times 10^{-4}$ (más de $16$ veces más preciso que RK3 con el mismo paso $h = 0.2$). Además, los valores $w_1 = 0.829293$, $w_2 = 1.214076$ y $w_3 = 1.648922$ constituyen el arranque exacto utilizado en los métodos multipaso **Adams-Bashforth** y **Adams-Moulton** sobre este mismo PVI.

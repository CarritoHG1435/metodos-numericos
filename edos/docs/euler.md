# Método de Euler

Las ecuaciones diferenciales ordinarias (EDOs) permiten modelar procesos físicos, químicos, económicos y biológicos; por ejemplo, la ecuación del péndulo no lineal $\frac{d^2\theta}{dt^2} + \frac{g}{L}\sin\theta = 0$ no admite solución analítica en términos de funciones elementales y requiere métodos numéricos.

El **método de Euler** es el esquema explícito de un paso más sencillo para aproximar la solución de un Problema de Valor Inicial (PVI) de primer orden. Se obtiene directamente al truncar el desarrollo de Taylor en el término lineal y alcanza un orden de precisión global $O(h)$.

---

## Problema de Valor Inicial (PVI)

En general, una EDO explícita de orden $n$ tiene la forma:

$$
y^{(n)}(t) = f\!\left(t,\, y,\, y',\, y'',\, \dots,\, y^{(n-1)}\right)
$$

acompañada de $n$ **condiciones iniciales** $y(t_0),\, y'(t_0),\, \dots,\, y^{(n-1)}(t_0)$ que seleccionan una única trayectoria dentro de la familia de soluciones. Por ejemplo, la ecuación elemental $y' = 3t^2$ tiene solución general $y(t) = \int 3t^2\,dt = t^3 + C$; al imponer una condición inicial como $y(3) = 1$, se obtiene $1 = 3^3 + C \implies C = -26$, es decir, la solución particular $y(t) = t^3 - 26$.

Para el caso de primer orden en un intervalo $[a, b] = [t_0, t_n]$, el PVI se plantea como:

$$
y'(t) = f(t, y), \qquad a \le t \le b, \qquad y(a) = \alpha_0
$$

Se particiona $[a, b]$ en $n$ subintervalos de igual tamaño mediante una malla uniforme:

$$
h = \frac{b - a}{n} = \frac{t_n - t_0}{n}, \qquad t_i = a + i h \qquad (i = 0, 1, \dots, n)
$$

El objetivo es construir aproximaciones $w_i \approx y(t_i)$ en cada nodo $t_i$, partiendo de $w_0 = \alpha_0$.

---

## Deducción desde el desarrollo de Taylor

Suponiendo que la solución exacta $y(t)$ es suficientemente derivable en $[a, b]$, su desarrollo de Taylor alrededor de $t_0$ es:

$$
y(t) = y(t_0) + \frac{t - t_0}{1!}\,y'(t_0) + \frac{(t - t_0)^2}{2!}\,y''\!\bigl(\xi(t)\bigr)
$$

Truncando la serie al término de primer grado y usando la ecuación diferencial $y'(t_0) = f\bigl(t_0, y(t_0)\bigr)$, resulta la aproximación lineal:

$$
y(t) \approx y(t_0) + (t - t_0)\,f\!\bigl(t_0, y(t_0)\bigr)
$$

Al evaluar en $t = t_1 = t_0 + h$ con $y(t_0) = w_0 = \alpha_0$, se obtiene el primer paso:

$$
w_1 = w_0 + (t_1 - t_0)\,f(t_0, w_0) = w_0 + h\,f(t_0, w_0)
$$

Para avanzar hacia $t_2, t_3, \dots, t_n$, **no** conviene mantener el centro del desarrollo fijo en $t_0$ (es decir, tomar $w_2 = w_0 + 2h\,f(t_0, w_0)$), pues el error cuadrático crecería con $(t_i - t_0)^2$. En su lugar, se vuelve a expandir Taylor alrededor de cada nodo recién alcanzado $t_i$ con incremento $t_{i+1} - t_i = h$:

$$
y(t_{i+1}) \approx y(t_i) + h\,f\!\bigl(t_i, y(t_i)\bigr)
$$

Reemplazando $y(t_i)$ por su aproximación $w_i$ se obtiene la **fórmula iterativa del método de Euler**:

$$
w_0 = \alpha_0, \qquad w_{i+1} = w_i + h\,f(t_i, w_i), \qquad i \in \{0, 1, \dots, n - 1\}
$$

Geométricamente, en cada subintervalo $[t_i, t_{i+1}]$ el método avanza sobre la recta tangente de pendiente $f(t_i, w_i)$ calculada en el punto actual $(t_i, w_i)$.

---

## Análisis de error y consideraciones prácticas

### Error local de truncamiento

Por el teorema de Taylor con residuo de Lagrange alrededor de $t_i$, para algún $\xi_i \in (t_i, t_{i+1})$:

$$
y(t_{i+1}) = y(t_i) + h\,f\!\bigl(t_i, y(t_i)\bigr) + \frac{h^2}{2}\,y''(\xi_i)
$$

El **error local de truncamiento** $\tau_{i+1}(h)$ (definido como el residuo por unidad de paso al sustituir la solución exacta en el esquema numérico) es:

$$
\tau_{i+1}(h) = \frac{y(t_{i+1}) - \bigl[y(t_i) + h\,f\!\bigl(t_i, y(t_i)\bigr)\bigr]}{h} = \frac{h}{2}\,y''(\xi_i) = O(h)
$$

Mientras el error cometido en un solo paso es $O(h^2)$, el error local de truncamiento es $O(h)$.

### Error global y consideraciones de uso

* **Orden global $O(h)$:** Al recorrer $[a, b]$ en $n = \frac{b - a}{h}$ pasos, si $f$ satisface una condición de Lipschitz respecto a $y$ y $\lvert y''(t)\rvert \le M$ en $[a, b]$, el error global acumulado $\lvert y(t_i) - w_i\rvert$ resulta proporcional a $h$. En consecuencia, reducir el paso $h$ a la mitad reduce aproximadamente a la mitad el error final.
* **Costo computacional:** Solo requiere **$1$ evaluación de $f$ por paso**, por lo que es muy económico y fácil de implementar.
* **Limitación práctica:** Al tener convergencia lineal $O(h)$, alcanzar alta precisión exige pasos $h$ muy pequeños (elevando el número de iteraciones y el error de redondeo). En la práctica suele emplearse con fines introductorios o como punto de partida para comprender métodos de orden superior como Taylor y Runge-Kutta.

---

## Ejemplo desarrollado (del apunte)

Aproximar la solución del PVI:

$$
y' = 3t^2, \qquad 1 \le t \le 3, \qquad y(1) = 3
$$

utilizando el método de Euler con $n = 20$ subintervalos.

### 1. Parámetros y solución exacta

* **Tamaño de paso:** $h = \dfrac{3 - 1}{20} = 0.1$, con nodos $t_i = 1 + 0.1\,i$ para $i = 0, 1, \dots, 20$.
* **Solución analítica:** Integrando $y' = 3t^2$ resulta $y(t) = t^3 + C$. Con la condición inicial $y(1) = 3$:
  $$
  3 = 1^3 + C \implies C = 2 \implies y(t) = t^3 + 2
  $$
  En particular, el valor exacto en el extremo derecho es $y(3) = 3^3 + 2 = 29$.

### 2. Cálculo explícito de los primeros pasos

Partiendo de $w_0 = \alpha_0 = 3$ en $t_0 = 1.0$:

* **Paso $i = 0$ ($t_0 = 1.0 \to t_1 = 1.1$):**
  $$
  f(t_0, w_0) = 3(1.0)^2 = 3.0000, \qquad w_1 = 3 + 0.1\,(3.0000) = 3.300000
  $$
  Valor exacto: $y(1.1) = 1.1^3 + 2 = 3.331000$, error absoluto $0.031000$.
* **Paso $i = 1$ ($t_1 = 1.1 \to t_2 = 1.2$):**
  $$
  f(t_1, w_1) = 3(1.1)^2 = 3.6300, \qquad w_2 = 3.3 + 0.1\,(3.6300) = 3.663000
  $$
  Valor exacto: $y(1.2) = 1.2^3 + 2 = 3.728000$, error absoluto $0.065000$.
* **Paso $i = 2$ ($t_2 = 1.2 \to t_3 = 1.3$):**
  $$
  f(t_2, w_2) = 3(1.2)^2 = 4.3200, \qquad w_3 = 3.663 + 0.1\,(4.3200) = 4.095000
  $$
  Valor exacto: $y(1.3) = 1.3^3 + 2 = 4.197000$, error absoluto $0.102000$.

### 3. Tabla completa de iteraciones ($i = 0, \dots, 20$)

| $i$ | $t_i$ | $w_i$ | $f(t_i, w_i)$ | $y(t_i)$ exacta | Error absoluto |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $1.0$ | $3.000000$ | $3.0000$ | $3.000000$ | $0.000000$ |
| $1$ | $1.1$ | $3.300000$ | $3.6300$ | $3.331000$ | $0.031000$ |
| $2$ | $1.2$ | $3.663000$ | $4.3200$ | $3.728000$ | $0.065000$ |
| $3$ | $1.3$ | $4.095000$ | $5.0700$ | $4.197000$ | $0.102000$ |
| $4$ | $1.4$ | $4.602000$ | $5.8800$ | $4.744000$ | $0.142000$ |
| $5$ | $1.5$ | $5.190000$ | $6.7500$ | $5.375000$ | $0.185000$ |
| $6$ | $1.6$ | $5.865000$ | $7.6800$ | $6.096000$ | $0.231000$ |
| $7$ | $1.7$ | $6.633000$ | $8.6700$ | $6.913000$ | $0.280000$ |
| $8$ | $1.8$ | $7.500000$ | $9.7200$ | $7.832000$ | $0.332000$ |
| $9$ | $1.9$ | $8.472000$ | $10.8300$ | $8.859000$ | $0.387000$ |
| $10$ | $2.0$ | $9.555000$ | $12.0000$ | $10.000000$ | $0.445000$ |
| $11$ | $2.1$ | $10.755000$ | $13.2300$ | $11.261000$ | $0.506000$ |
| $12$ | $2.2$ | $12.078000$ | $14.5200$ | $12.648000$ | $0.570000$ |
| $13$ | $2.3$ | $13.530000$ | $15.8700$ | $14.167000$ | $0.637000$ |
| $14$ | $2.4$ | $15.117000$ | $17.2800$ | $15.824000$ | $0.707000$ |
| $15$ | $2.5$ | $16.845000$ | $18.7500$ | $17.625000$ | $0.780000$ |
| $16$ | $2.6$ | $18.720000$ | $20.2800$ | $19.576000$ | $0.856000$ |
| $17$ | $2.7$ | $20.748000$ | $21.8700$ | $21.683000$ | $0.935000$ |
| $18$ | $2.8$ | $22.935000$ | $23.5200$ | $23.952000$ | $1.017000$ |
| $19$ | $2.9$ | $25.287000$ | $25.2300$ | $26.389000$ | $1.102000$ |
| $20$ | $3.0$ | **$27.810000$** | $27.0000$ | **$29.000000$** | **$1.190000$** |

> **Observación:** Como $y''(t) = 6t > 0$ en $[1, 3]$, la solución exacta es estrictamente convexa y las rectas tangentes de Euler quedan siempre por debajo de la curva. En $t = 3.0$, la aproximación es $w_{20} = 27.810000$ con un error absoluto de $\lvert y(3) - w_{20}\rvert = 1.190000$.

# Aproximación Lineal por Mínimos Cuadrados

Cuando se dispone de un conjunto de mediciones experimentales $(x_1, y_1), (x_2, y_2), \dots, (x_m, y_m)$ afectadas por ruido o dispersión, **interpolar** todos los puntos mediante un polinomio de grado $m - 1$ suele producir oscilaciones irreales. En su lugar, la **aproximación por mínimos cuadrados** busca una función sencilla —en este primer caso, una recta— que capture la tendencia global minimizando la suma de los cuadrados de los errores verticales.

---

## Planteamiento del problema

Dado un conjunto de $m$ datos discretos $(x_i, y_i)$ para $i = 1, 2, \dots, m$, se propone ajustar la función lineal:

$$
P_1(x) = a_0 + a_1 x
$$

Para cada punto $(x_i, y_i)$, la desviación o **residuo vertical** entre el dato observado y la recta es:

$$
h_i = y_i - P_1(x_i) = y_i - (a_0 + a_1 x_i)
$$

El criterio de **mínimos cuadrados** define la función de error cuadrático total como la suma de los cuadrados de los residuos:

$$
E(a_0, a_1) = \sum_{i=1}^{m} h_i^2 = \sum_{i=1}^{m} \bigl[y_i - (a_0 + a_1 x_i)\bigr]^2
$$

El objetivo es hallar los coeficientes $a_0$ y $a_1$ que minimizan $E(a_0, a_1)$. Elevar los residuos al cuadrado evita que errores positivos y negativos se cancelen entre sí y produce una función convexa y derivable con un único mínimo global (siempre que no todos los $x_i$ sean idénticos).

---

## Deducción de las ecuaciones normales

Una condición necesaria para que $(a_0, a_1)$ sea un mínimo de $E(a_0, a_1)$ es que sus derivadas parciales de primer orden se anulen simultáneamente:

$$
\frac{\partial E(a_0, a_1)}{\partial a_0} = 0 \qquad \text{y} \qquad \frac{\partial E(a_0, a_1)}{\partial a_1} = 0
$$

### 1. Derivada parcial respecto a $a_0$

Expandiendo el cuadrado del residuo:

$$
\frac{\partial E}{\partial a_0} = \frac{\partial}{\partial a_0} \sum_{i=1}^{m} \Bigl(y_i^2 - 2 y_i (a_0 + a_1 x_i) + (a_0 + a_1 x_i)^2\Bigr)
$$

$$
= \sum_{i=1}^{m} \bigl[-2 y_i + 2(a_0 + a_1 x_i)\bigr] = -2 \sum_{i=1}^{m} y_i + 2 \sum_{i=1}^{m} a_0 + 2 \sum_{i=1}^{m} a_1 x_i = 0
$$

Dividiendo entre $2$ y despejando el término independiente, se obtiene la **ecuación normal (1)**:

$$
m\,a_0 + \left(\sum_{i=1}^{m} x_i\right) a_1 = \sum_{i=1}^{m} y_i \tag{1}
$$

### 2. Derivada parcial respecto a $a_1$

Derivando ahora con respecto a $a_1$:

$$
\frac{\partial E}{\partial a_1} = \sum_{i=1}^{m} 2 \bigl(y_i - a_0 - a_1 x_i\bigr)(-x_i) = -2 \sum_{i=1}^{m} x_i y_i + 2 a_0 \sum_{i=1}^{m} x_i + 2 a_1 \sum_{i=1}^{m} x_i^2 = 0
$$

Dividiendo entre $2$, resulta la **ecuación normal (2)**:

$$
\left(\sum_{i=1}^{m} x_i\right) a_0 + \left(\sum_{i=1}^{m} x_i^2\right) a_1 = \sum_{i=1}^{m} x_i y_i \tag{2}
$$

---

## Sistema normal $2 \times 2$ y solución explícita (Cramer)

Agrupando las ecuaciones (1) y (2) en forma matricial:

$$
\begin{pmatrix}
m & \displaystyle\sum_{i=1}^{m} x_i \\[10pt]
\displaystyle\sum_{i=1}^{m} x_i & \displaystyle\sum_{i=1}^{m} x_i^2
\end{pmatrix}
\begin{pmatrix}
a_0 \\[6pt]
a_1
\end{pmatrix}
=
\begin{pmatrix}
\displaystyle\sum_{i=1}^{m} y_i \\[10pt]
\displaystyle\sum_{i=1}^{m} x_i y_i
\end{pmatrix}
$$

Resolviendo mediante la **regla de Cramer**, con determinante del sistema:

$$
\Delta = m \sum_{i=1}^{m} x_i^2 - \left(\sum_{i=1}^{m} x_i\right)^2
$$

se obtienen las fórmulas cerradas para los coeficientes de la recta de regresión:

$$
a_0 = \frac{\left(\displaystyle\sum_{i=1}^{m} x_i^2\right)\left(\displaystyle\sum_{i=1}^{m} y_i\right) - \left(\displaystyle\sum_{i=1}^{m} x_i\right)\left(\displaystyle\sum_{i=1}^{m} x_i y_i\right)}{m \displaystyle\sum_{i=1}^{m} x_i^2 - \left(\displaystyle\sum_{i=1}^{m} x_i\right)^2}
$$

$$
a_1 = \frac{m \displaystyle\sum_{i=1}^{m} x_i y_i - \left(\displaystyle\sum_{i=1}^{m} x_i\right)\left(\displaystyle\sum_{i=1}^{m} y_i\right)}{m \displaystyle\sum_{i=1}^{m} x_i^2 - \left(\displaystyle\sum_{i=1}^{m} x_i\right)^2}
$$

> **Condición de existencia:** Por la desigualdad de Cauchy-Schwarz, $\Delta = m\sum x_i^2 - (\sum x_i)^2 \ge 0$, y $\Delta > 0$ siempre que existan al menos dos abscisas $x_i$ distintas.

---

## Métricas de bondad de ajuste

Una vez determinada $P_1(x) = a_0 + a_1 x$, la calidad del ajuste se cuantifica con:

* **Error cuadrático total (SSE):** $E = \sum_{i=1}^{m} \bigl(y_i - P_1(x_i)\bigr)^2$.
* **Error cuadrático medio (RMSE):** $\text{RMSE} = \sqrt{\dfrac{E}{m}}$.
* **Coeficiente de determinación ($R^2$):**
  $$
  R^2 = 1 - \frac{\sum_{i=1}^{m}\bigl(y_i - P_1(x_i)\bigr)^2}{\sum_{i=1}^{m}(y_i - \bar{y})^2}, \qquad \bar{y} = \frac{1}{m}\sum_{i=1}^{m} y_i
  $$
  Un valor de $R^2$ cercano a $1$ indica que la recta explica casi toda la variabilidad de los datos.

---

## Ejemplo desarrollado

Ajustar una recta $P_1(x) = a_0 + a_1 x$ al conjunto de $m = 5$ datos:

| $i$ | $x_i$ | $y_i$ | $x_i^2$ | $x_i y_i$ | $P_1(x_i)$ | $y_i - P_1(x_i)$ | $(y_i - P_1(x_i))^2$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $1.0$ | $1.3$ | $1.0$ | $1.3$ | $1.62$ | $-0.32$ | $0.1024$ |
| $2$ | $2.0$ | $3.5$ | $4.0$ | $7.0$ | $2.91$ | $+0.59$ | $0.3481$ |
| $3$ | $3.0$ | $4.2$ | $9.0$ | $12.6$ | $4.20$ | $0.00$ | $0.0000$ |
| $4$ | $4.0$ | $5.0$ | $16.0$ | $20.0$ | $5.49$ | $-0.49$ | $0.2401$ |
| $5$ | $5.0$ | $7.0$ | $25.0$ | $35.0$ | $6.78$ | $+0.22$ | $0.0484$ |
| **Suma** | **$15.0$** | **$21.0$** | **$55.0$** | **$75.9$** | — | **$0.00$** | **$0.7390$** |

### Cálculo de determinantes y coeficientes

$$
\Delta = 5(55.0) - (15.0)^2 = 275.0 - 225.0 = 50.0
$$

$$
a_0 = \frac{55.0(21.0) - 15.0(75.9)}{50.0} = \frac{1155.0 - 1138.5}{50.0} = \frac{16.5}{50.0} = 0.33
$$

$$
a_1 = \frac{5(75.9) - 15.0(21.0)}{50.0} = \frac{379.5 - 315.0}{50.0} = \frac{64.5}{50.0} = 1.29
$$

Por lo tanto, la recta de mínimos cuadrados es:

$$
P_1(x) = 0.33 + 1.29\,x
$$

con error cuadrático total $E = 0.7390$ y coeficiente de determinación $R^2 = 0.957480$.

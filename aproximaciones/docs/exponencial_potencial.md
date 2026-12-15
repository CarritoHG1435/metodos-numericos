# Aproximación Exponencial y Potencial (por Linealización)

Muchos fenómenos físicos, biológicos y de ingeniería siguen leyes **no lineales** de tipo exponencial o potencial. Si se aplicara directamente el criterio de mínimos cuadrados sobre el modelo no lineal, las derivadas parciales conducirían a sistemas de ecuaciones **no lineales** difíciles de resolver. Sin embargo, aplicando el logaritmo natural se puede **linealizar** el modelo y reducir el problema a una aproximación lineal ordinaria.

---

## Caso a) Modelo exponencial: $y = b\,e^{ax}$

Las incógnitas del modelo son $a$ y $b$, con la condición $y_i > 0$ para todo $i = 1, \dots, m$ (y por tanto $b > 0$).

### Linealización mediante logaritmo natural

Aplicando $\ln(\cdot)$ a ambos miembros de $y = b\,e^{ax}$:

$$
\ln y = \ln\bigl(b\,e^{ax}\bigr) = \ln b + a x
$$

Introduciendo el cambio de variables:

$$
z = \ln y \iff y = e^z, \qquad c = \ln b \iff b = e^c
$$

la relación se transforma en una recta en el plano $(x, z)$:

$$
z = c + a x
$$

### Ecuaciones normales en el espacio linealizado

Se aplica la aproximación lineal por mínimos cuadrados a los pares transformados $(x_i, z_i) = (x_i, \ln y_i)$:

$$
\begin{pmatrix}
m & \displaystyle\sum_{i=1}^{m} x_i \\[10pt]
\displaystyle\sum_{i=1}^{m} x_i & \displaystyle\sum_{i=1}^{m} x_i^2
\end{pmatrix}
\begin{pmatrix}
c \\[6pt]
a
\end{pmatrix}
=
\begin{pmatrix}
\displaystyle\sum_{i=1}^{m} \ln y_i \\[10pt]
\displaystyle\sum_{i=1}^{m} x_i \ln y_i
\end{pmatrix}
$$

Una vez obtenidos $c$ y $a$, se recupera el parámetro original mediante:

$$
b = e^c \implies \hat{y}(x) = b\,e^{ax}
$$

---

## Caso b) Modelo potencial: $y = b\,x^a$

Las incógnitas vuelven a ser $a$ y $b$, pero ahora se requiere estrictamente $x_i > 0$ e $y_i > 0$ para todo $i = 1, \dots, m$.

### Linealización doble logarítmica

Aplicando $\ln(\cdot)$ a ambos lados de $y = b\,x^a$:

$$
\ln y = \ln b + a \ln x
$$

Definiendo las variables transformadas:

$$
u = \ln x, \qquad z = \ln y, \qquad c = \ln b \iff b = e^c
$$

se obtiene nuevamente una ecuación lineal en el plano $(\ln x, \ln y)$:

$$
z = c + a u
$$

### Ecuaciones normales en el espacio linealizado

Aplicando mínimos cuadrados lineales sobre los pares $(u_i, z_i) = (\ln x_i, \ln y_i)$:

$$
\begin{pmatrix}
m & \displaystyle\sum_{i=1}^{m} \ln x_i \\[10pt]
\displaystyle\sum_{i=1}^{m} \ln x_i & \displaystyle\sum_{i=1}^{m} (\ln x_i)^2
\end{pmatrix}
\begin{pmatrix}
c \\[6pt]
a
\end{pmatrix}
=
\begin{pmatrix}
\displaystyle\sum_{i=1}^{m} \ln y_i \\[10pt]
\displaystyle\sum_{i=1}^{m} (\ln x_i)(\ln y_i)
\end{pmatrix}
$$

Finalmente, se recupera $b = e^c$ y el modelo ajustado es $\hat{y}(x) = b\,x^a$.

---

## Observación importante sobre el error minimizado

Al linealizar, el procedimiento minimiza exactamente el error cuadrático en el **espacio logarítmico**:

$$
E_{\text{lin}} = \sum_{i=1}^{m} \bigl(\ln y_i - \hat{z}_i\bigr)^2
$$

y no estrictamente el error cuadrático en el espacio original $E = \sum_{i=1}^{m} (y_i - \hat{y}_i)^2$. No obstante, cuando los datos siguen razonablemente la ley exponencial o potencial, la aproximación obtenida es muy precisa, rápida y cerrada (sin necesidad de optimización iterativa). Conviene reportar tanto las métricas en el espacio original ($E$, $R^2$) como en el espacio linealizado ($R^2_{\text{lin}}$).

---

## Ejemplos desarrollados

### 1. Ajuste exponencial $y = b\,e^{ax}$

Para los $m = 4$ puntos $(1, 2.5), (2, 4.1), (3, 6.7), (4, 11.1)$, se calcula $z_i = \ln y_i$ y se resuelve el sistema linealizado:

| $i$ | $x_i$ | $y_i$ | $z_i = \ln y_i$ | $\hat{z}_i = c + a x_i$ | $\hat{y}_i = b e^{a x_i}$ | $y_i - \hat{y}_i$ | $(y_i - \hat{y}_i)^2$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $1.0$ | $2.5$ | $0.916291$ | $0.914620$ | $2.495827$ | $+0.004173$ | $1.7416 \times 10^{-5}$ |
| $2$ | $2.0$ | $4.1$ | $1.410987$ | $1.410928$ | $4.099760$ | $+0.000240$ | $5.7668 \times 10^{-8}$ |
| $3$ | $3.0$ | $6.7$ | $1.902108$ | $1.907237$ | $6.734454$ | $-0.034454$ | $1.1871 \times 10^{-3}$ |
| $4$ | $4.0$ | $11.1$ | $2.406945$ | $2.403545$ | $11.062324$ | $+0.037676$ | $1.4195 \times 10^{-3}$ |

Del ajuste lineal sobre $(x_i, z_i)$ resulta:

$$
c \approx 0.418312 \implies b = e^{0.418312} \approx 1.519394, \qquad a \approx 0.496308
$$

Por lo tanto, el modelo ajustado es:

$$
y \approx 1.519394\,e^{0.496308\,x}
$$

con $E \approx 0.002624$, $R^2 \approx 0.999938$ y $R^2_{\text{lin}} \approx 0.999967$.

### 2. Ajuste potencial $y = b\,x^a$

Para los $m = 4$ puntos $(1, 2.1), (2, 7.9), (3, 18.2), (4, 31.8)$, aplicando $u_i = \ln x_i$ y $z_i = \ln y_i$ se obtiene:

$$
c \approx 0.731124 \implies b = e^{0.731124} \approx 2.077414, \qquad a \approx 1.965100
$$

Resultando el modelo potencial:

$$
y \approx 2.077414\,x^{1.965100}
$$

con error cuadrático original $E \approx 0.104951$, $R^2 \approx 0.999794$ y $R^2_{\text{lin}} \approx 0.999771$.

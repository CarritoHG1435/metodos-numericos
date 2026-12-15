# Método de Falsa Posición (Regula Falsi)

El **método de Falsa Posición** (o *Regula Falsi*) es un método **cerrado** para encontrar una raíz de $f(x) = 0$ en un intervalo $[a, b]$ donde $f$ es continua y cumple la condición de Bolzano $f(a)\cdot f(b) < 0$.

A diferencia de la bisección —que siempre divide el intervalo exactamente a la mitad sin considerar la magnitud de $f(a)$ y $f(b)$—, la falsa posición une los extremos $(a, f(a))$ y $(b, f(b))$ mediante una **recta secante** y toma su intersección con el eje $x$ como nueva aproximación $c$.

---

## Fórmula de iteración

La recta secante que pasa por $(a, f(a))$ y $(b, f(b))$ es:

$$
y - f(b) = \frac{f(b) - f(a)}{b - a}\,(x - b)
$$

Igualando $y = 0$ y despejando $x = c$ se obtiene el punto de falsa posición:

$$
c = b - f(b)\,\frac{b - a}{f(b) - f(a)} = \frac{a\,f(b) - b\,f(a)}{f(b) - f(a)}
$$

### Regla de actualización del intervalo

Para preservar siempre el cambio de signo y garantizar la convergencia:

* Si $f(c) = 0$: $c$ es la raíz exacta y el algoritmo termina.
* Si $f(a)\cdot f(c) < 0$: la raíz está en $[a, c]$, por lo que se actualiza $b \leftarrow c$.
* Si $f(c)\cdot f(b) < 0$: la raíz está en $[c, b]$, por lo que se actualiza $a \leftarrow c$.

### Criterio de parada

El proceso continúa hasta que el error relativo aproximado entre iteraciones sucesivas sea menor o igual que la tolerancia $\varepsilon$ (o se alcance el máximo de iteraciones):

$$
E_{\text{rel}} = \left|\frac{c_k - c_{k-1}}{c_k}\right| \le \varepsilon \qquad (c_k \neq 0)
$$

---

## Comparación con Bisección y Secante

| Característica | Bisección | Falsa Posición | Secante |
| :--- | :--- | :--- | :--- |
| **Tipo de método** | Cerrado | Cerrado | Abierto |
| **Convergencia garantizada** | Sí (si $f(a)f(b)<0$) | Sí (si $f(a)f(b)<0$) | No garantizada |
| **Usa magnitud de $f(x)$** | No (solo signos) | Sí (recta secante) | Sí (recta secante) |
| **Limitación típica** | Convergencia lenta ($1/2$ por paso) | Un extremo puede quedar estancado si $f$ es muy convexa/cóncava | Puede divergir o dividir por $f(p_1)-f(p_0)\approx 0$ |

---

## Ejemplo desarrollado

Encontrar la raíz de $f(x) = x^3 - x - 2 = 0$ en $[1, 2]$ con tolerancia $\varepsilon = 10^{-6}$.

1. **Verificación de cambio de signo:** $f(1) = -2 < 0$ y $f(2) = 4 > 0$, luego $f(1)\cdot f(2) = -8 < 0$.
2. **Primera aproximación:**
   $$
   c_0 = 2 - 4\cdot\frac{2 - 1}{4 - (-2)} = 2 - \frac{4}{6} = \frac{4}{3} \approx 1.333333
   $$
   Como $f(1.333333) \approx -0.962963 < 0$, el cambio de signo queda en $[1.333333,\, 2]$ y se actualiza $a \leftarrow c_0$.

### Primeras iteraciones

| Iteración | $a$ | $b$ | $c$ | Error relativo |
| :---: | :---: | :---: | :---: | :---: |
| $0$ | $1.000000$ | $2.000000$ | $1.333333$ | $0.500000$ |
| $1$ | $1.333333$ | $2.000000$ | $1.462687$ | $0.088435$ |
| $2$ | $1.462687$ | $2.000000$ | $1.504019$ | $0.027481$ |
| $3$ | $1.504019$ | $2.000000$ | $1.516331$ | $0.008119$ |
| $4$ | $1.516331$ | $2.000000$ | $1.519919$ | $0.002361$ |
| $5$ | $1.519919$ | $2.000000$ | $1.520957$ | $0.000683$ |

Al cabo de $12$ iteraciones se alcanza $c \approx 1.52137946$ con $f(c) \approx -1.46 \times 10^{-6}$ (obsérvese cómo el extremo derecho $b = 2$ permaneció fijo debido a que $f''(x) = 6x > 0$ en $[1, 2]$).

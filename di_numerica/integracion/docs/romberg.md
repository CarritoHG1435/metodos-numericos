# Método de Integración de Romberg

El **método de Romberg** combina la **Regla del Trapecio Compuesta** con la **Extrapolación de Richardson** para aproximar la integral definida $\int_a^b f(x)\,dx$ con orden de precisión creciente $O(h^2) \to O(h^4) \to O(h^6) \to \dots \to O(h^{2n})$.

---

## Fundamento matemático

Al aplicar la regla del trapecio compuesta en $[a, b]$ con $N_i = 2^i$ subintervalos iguales ($h_i = \frac{b - a}{2^i}$):

$$
T(h_i) = \frac{h_i}{2}\left[f(a) + 2\sum_{k = 1}^{2^i - 1} f(a + k h_i) + f(b)\right]
$$

Por la fórmula de Euler–Maclaurin, si $f$ es suficientemente derivable en $[a, b]$, el error de la regla del trapecio compuesta contiene **únicamente potencias pares** de $h$:

$$
\int_a^b f(x)\,dx - T(h) = k_1 h^2 + k_2 h^4 + k_3 h^6 + \dots
$$

Al reducir el paso a la mitad ($h \to h/2$, es decir, duplicar los subintervalos $N_i = 2^i$), cada término $h^{2j}$ se divide entre $2^{2j} = 4^j$. Por ello, al extrapolar en la columna $j$ el denominador es $4^j - 1$ ($3, 15, 63, 255, \dots$).

---

## Formulación matricial (Matriz de Romberg $R$)

Se construye una **matriz triangular inferior** $R$ de tamaño $n \times n$:

* **Columna $0$ ($j = 0$, Trapecio Compuesto con $N_i = 2^i$ subintervalos, orden $O(h^2)$):**
  $$
  R_{i, 0} = T\!\left(\frac{b - a}{2^i}\right), \qquad i = 0, 1, \dots, n - 1
  $$
* **Columnas extrapoladas ($j = 1, 2, \dots, n - 1$ y $i = j, \dots, n - 1$, orden $O(h^{2j + 2})$):**
  $$
  R_{i, j} = R_{i, j - 1} + \frac{R_{i, j - 1} - R_{i - 1, j - 1}}{4^j - 1}
  $$

| Fila $i$ | Subintervalos $N_i = 2^i$ | $j = 0\;\;O(h^2)$ | $j = 1\;\;O(h^4)$ $(\div 3)$ | $j = 2\;\;O(h^6)$ $(\div 15)$ | $j = 3\;\;O(h^8)$ $(\div 63)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $1$ | $R_{0,0}$ | | | |
| $1$ | $2$ | $R_{1,0}$ | $R_{1,1}$ | | |
| $2$ | $4$ | $R_{2,0}$ | $R_{2,1}$ | $R_{2,2}$ | |
| $3$ | $8$ | $R_{3,0}$ | $R_{3,1}$ | $R_{3,2}$ | **$R_{3,3}$** |

> **Observación:** La columna $j = 1$ ($O(h^4)$) coincide algebraicamente con la **Regla de Simpson 1/3 Compuesta** y la columna $j = 2$ ($O(h^6)$) con la regla de Boole. La mejor aproximación es $R_{n-1, n-1}$ en la esquina inferior derecha.

---

## Ejemplo desarrollado

Aproximar $\int_0^{\pi} \sin(x)\,dx = 2$ usando Romberg con $n = 4$ niveles ($N_i = 1, 2, 4, 8$):

| $i$ | $N_i = 2^i$ | $R_{i, 0}\;\;O(h^2)$ | $R_{i, 1}\;\;O(h^4)$ $(\div 3)$ | $R_{i, 2}\;\;O(h^6)$ $(\div 15)$ | $R_{i, 3}\;\;O(h^8)$ $(\div 63)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $1$ | $0.000000000$ | — | — | — |
| $1$ | $2$ | $1.570796327$ | $2.094395102$ | — | — |
| $2$ | $4$ | $1.896118898$ | $2.004559755$ | $1.998570732$ | — |
| $3$ | $8$ | $1.974231602$ | $2.000269170$ | $1.999983131$ | **$2.000005550$** |

Con solo $8$ subintervalos en la última fila, el trapecio compuesto da $1.974232$ (error $\approx 2.58 \times 10^{-2}$), mientras que la extrapolación de Romberg alcanza $2.000005550$ (error $\approx 5.55 \times 10^{-6}$).

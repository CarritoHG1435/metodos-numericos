# Interpolación de Neville

El **método de Neville** permite construir y evaluar de forma recursiva el polinomio interpolante en un conjunto de puntos $(x_0, y_0), (x_1, y_1), \dots, (x_n, y_n)$ sin necesidad de resolver sistemas de ecuaciones ni calcular polinomios base por separado.

---

## Notación

$P_{i,\, i+1,\, i+2,\, \dots,\, k}(x)$ denota al polinomio interpolante que pasa por los puntos $(x_i, y_i), (x_{i+1}, y_{i+1}), \dots, (x_k, y_k)$.

* Por ejemplo, $P_{1, 2, 3}(x)$ interpola en $(x_1, y_1), (x_2, y_2), (x_3, y_3)$ y $P_{2, 3, 5}(x)$ interpola en $(x_2, y_2), (x_3, y_3), (x_5, y_5)$ (ambos son de grado a lo sumo $2$).
* En general, si $m_1, m_2, \dots, m_k \in \{0, 1, \dots, n\}$ son índices distintos entre sí, entonces $P_{m_1, m_2, \dots, m_k}(x)$ es el polinomio interpolante en $(x_{m_1}, y_{m_1}), \dots, (x_{m_k}, y_{m_k})$ y tiene grado a lo sumo $k - 1$.

---

## Deducción recursiva

Consideremos los puntos $(x_0, y_0), \dots, (x_4, y_4)$ y dos subpolinomios donde falta exactamente un nodo en cada uno:
* $P_{0, 1, 3, 4}(x)$ *(falta $x_2$)*
* $P_{0, 1, 2, 4}(x)$ *(falta $x_3$)*

Podemos combinar ambos polinomios para obtener el polinomio interpolante en todos los puntos:

$$
P(x) = \frac{(x - x_2)\,P_{0, 1, 3, 4}(x) - (x - x_3)\,P_{0, 1, 2, 4}(x)}{x_3 - x_2}
$$

Verificando en los nodos:
* En $x_0, x_1, x_4$ (donde ambos subpolinomios valen $y_l$):
  $$P(x_l) = \frac{y_l\bigl[(x_l - x_2) - (x_l - x_3)\bigr]}{x_3 - x_2} = \frac{y_l(x_3 - x_2)}{x_3 - x_2} = y_l$$
* En $x_2$: el primer término se anula por $(x_2 - x_2) = 0$ y $P_{0, 1, 2, 4}(x_2) = y_2$, luego $P(x_2) = \frac{-(x_2 - x_3)y_2}{x_3 - x_2} = y_2$.
* En $x_3$: el segundo término se anula por $(x_3 - x_3) = 0$ y $P_{0, 1, 3, 4}(x_3) = y_3$, luego $P(x_3) = \frac{(x_3 - x_2)y_3}{x_3 - x_2} = y_3$.

### Fórmula general

Para los puntos $(x_k, y_k), \dots, (x_m, y_m)$ y dos índices $i \neq j$:

$$
P_{k, k+1, \dots, m}(x) = \frac{(x - x_j)\,P_{k, \dots, j-1, j+1, \dots, m}(x) - (x - x_i)\,P_{k, \dots, i-1, i+1, \dots, m}(x)}{x_i - x_j}
$$

---

## Tabla de Neville y representación matricial (Matriz $N$)

Organizando los subpolinomios en una matriz triangular inferior $N$:

| $x_i$ | $j = 0$ ($N_{i,0}$) | $j = 1$ ($N_{i,1}$) | $j = 2$ ($N_{i,2}$) | $j = 3$ ($N_{i,3}$) |
| :---: | :---: | :---: | :---: | :---: |
| $x_0$ | $N_{0,0} = P_0 = y_0$ | | | |
| $x_1$ | $N_{1,0} = P_1 = y_1$ | $N_{1,1} = P_{0,1}(x)$ | | |
| $x_2$ | $N_{2,0} = P_2 = y_2$ | $N_{2,1} = P_{1,2}(x)$ | $N_{2,2} = P_{0,1,2}(x)$ | |
| $x_3$ | $N_{3,0} = P_3 = y_3$ | $N_{3,1} = P_{2,3}(x)$ | $N_{3,2} = P_{1,2,3}(x)$ | $N_{3,3} = P_{0,1,2,3}(x)$ |

La relación de recurrencia para calcular cada elemento $N_{i, j}$ ($j \ge 1$, $i \ge j$) es:

$$
N_{i, j} = \frac{(x - x_{i - j})\,N_{i, j - 1} - (x - x_i)\,N_{i - 1, j - 1}}{x_i - x_{i - j}}
$$

El polinomio interpolante final corresponde a la esquina inferior derecha $N_{n, n} = P_{0, 1, \dots, n}(x)$.

---

## Ejemplo desarrollado

Aplicando el método de Neville en los puntos $(1, f(1))$, $(1.2, f(1.2))$, $(1.4, f(1.4))$ y $(1.6, f(1.6))$ con $f(x) = x^2 \operatorname{sen}(x)$ para aproximar en $x = 1.3$:

| $x_i$ | $N_{i, 0}$ | $N_{i, 1}$ | $N_{i, 2}$ | $N_{i, 3}$ |
| :---: | :---: | :---: | :---: | :---: |
| $1.0$ | $0.841471$ | — | — | — |
| $1.2$ | $1.342136$ | $1.592469$ | — | — |
| $1.4$ | $1.931481$ | $1.636809$ | $1.625724$ | — |
| $1.6$ | $2.558908$ | $1.617768$ | $1.632049$ | **$1.628886$** |

Se obtiene $P_{0,1,2,3}(1.3) \approx 1.628886$ (valor exacto $f(1.3) \approx 1.628413$).

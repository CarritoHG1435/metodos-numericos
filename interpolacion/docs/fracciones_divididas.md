# Interpolación por Diferencias Divididas (Newton)

Si expresamos el polinomio interpolante en los $n + 1$ puntos $(x_0, f_0), (x_1, f_1), \dots, (x_n, f_n)$ en la **forma de Newton**:

$$
P(x) = a_0 + a_1(x - x_0) + a_2(x - x_0)(x - x_1) + \dots + a_n(x - x_0)(x - x_1)\cdots(x - x_{n-1})
$$

las **diferencias divididas** permiten obtener de forma directa y recursiva los coeficientes $a_0, a_1, a_2, \dots, a_n$.

---

## Definición de diferencias divididas

Dados los puntos $(x_0, f_0), (x_1, f_1), \dots, (x_n, f_n)$ con abscisas distintas entre sí:

* **Orden $0$:**
  $$
  f[x_i] = f_i
  $$

* **Orden $1$:**
  $$
  f[x_i, x_{i+1}] = \frac{f_{i+1} - f_i}{x_{i+1} - x_i}
  $$

* **Orden $2$:**
  $$
  f[x_i, x_{i+1}, x_{i+2}] = \frac{f[x_{i+1}, x_{i+2}] - f[x_i, x_{i+1}]}{x_{i+2} - x_i}
  $$

* **En general (orden $k$ para $k + 1$ puntos):**
  $$
  f[x_i, x_{i+1}, x_{i+2}, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}
  $$

---

## Deducción de los coeficientes $a_i$

Si $P(x)$ es el polinomio interpolante ($P(x_i) = f_i$):

* **a) Para $x_0$:**
  $$
  P(x_0) = f_0 \iff a_0 + 0 = f_0 \iff a_0 = f[x_0]
  $$

* **b) Para $x_1$:**
  $$
  P(x_1) = f_1 \iff a_0 + a_1(x_1 - x_0) = f_1 \iff a_1 = \frac{f_1 - f_0}{x_1 - x_0} = \frac{f[x_1] - f[x_0]}{x_1 - x_0} = f[x_0, x_1]
  $$

* **c) Para $x_2$:**
  $$
  P(x_2) = f_2 \iff a_0 + a_1(x_2 - x_0) + a_2(x_2 - x_0)(x_2 - x_1) = f_2
  $$
  Despejando $a_2$ y sumando y restando $f_1$ en el numerador:
  $$
  a_2 = \frac{f_2 - f_0 - f[x_0, x_1](x_2 - x_0) + f_1 - f_1}{(x_2 - x_0)(x_2 - x_1)} = \frac{f[x_1, x_2] - f[x_0, x_1]}{x_2 - x_0} = f[x_0, x_1, x_2]
  $$

* **En general:** $a_i = f[x_0, x_1, \dots, x_i]$, por lo que:

$$
P(x) = f[x_0] + f[x_0, x_1](x - x_0) + f[x_0, x_1, x_2](x - x_0)(x - x_1) + \dots + f[x_0, x_1, \dots, x_n](x - x_0)(x - x_1)\cdots(x - x_{n-1})
$$

---

## Puntos igualmente espaciados (Newton progresivo)

Cuando los nodos están igualmente espaciados ($x_{i+1} - x_i = h$ para $i = 0, 1, \dots, n - 1$), se tiene $x_i = x_0 + i h$. Haciendo el cambio de variable $x = x_0 + sh$ (es decir, $s = \frac{x - x_0}{h}$):

$$
x - x_0 = sh, \qquad x - x_1 = h(s - 1), \qquad \dots, \qquad x - x_{n-1} = h(s - n + 1)
$$

Sustituyendo en $P(x)$:

$$
P(x) = f[x_0] + f[x_0, x_1]sh + f[x_0, x_1, x_2]h^2 s(s - 1) + \dots + f[x_0, x_1, \dots, x_n]h^n s(s - 1)\cdots(s - n + 1)
$$

---

## Ejemplo desarrollado

Obtener el polinomio interpolante para $f(x) = x^2 \operatorname{sen}(x)$ en los nodos $x_0 = 1.0$, $x_1 = 1.2$, $x_2 = 1.4$, $x_3 = 1.6$.

### Tabla de diferencias divididas

| $x_i$ | $f[x_i]$ | $f[x_i, x_{i+1}]$ | $f[x_i, x_{i+1}, x_{i+2}]$ | $f[x_i, \dots, x_{i+3}]$ |
| :---: | :---: | :---: | :---: | :---: |
| $1.0$ | **$0.841471$** | — | — | — |
| $1.2$ | $1.342136$ | **$2.503326$** | — | — |
| $1.4$ | $1.931481$ | $2.946726$ | **$1.108499$** | — |
| $1.6$ | $2.558908$ | $3.137135$ | $0.476022$ | **$-1.054128$** |

Tomando los coeficientes de la diagonal principal ($a_0, a_1, a_2, a_3$):

$$
P_3(x) = 0.841471 + 2.503326(x - 1.0) + 1.108499(x - 1.0)(x - 1.2) - 1.054128(x - 1.0)(x - 1.2)(x - 1.4)
$$

# Método de Deflación (con Müller y Horner)

El **método de deflación** se aplica para obtener **todas las raíces** (reales y complejas) de una función polinomial:

$$
P(x) = a_n x^n + a_{n-1} x^{n-1} + \dots + a_1 x + a_0
$$

Si $r_1$ es una raíz de $P(x)$ (es decir, $P(r_1) = 0$), entonces $(x - r_1)$ es un factor de $P(x)$ y al dividir se obtiene un **polinomio deflacionado** $Q(x)$ de grado $n - 1$:

$$
\frac{P(x)}{x - r_1} = Q(x)
$$

Repitiendo este proceso se van extrayendo las raíces una a una hasta reducir el polinomio a grado $2$, donde las dos últimas raíces se obtienen directamente con la **fórmula general**.

---

## Método de Horner (División Sintética)

Para optimizar la evaluación de $P(x_0)$, su derivada $P'(x_0)$ y el cálculo del polinomio cociente $Q(x)$ en cada paso de deflación, se utiliza el **método de Horner**:

Sea $P(x) = a_n x^n + a_{n-1} x^{n-1} + \dots + a_1 x + a_0$ un polinomio de grado $n$. Definimos recursivamente:

$$
b_n = a_n
$$

$$
b_k = a_k + b_{k+1} x_0, \qquad \text{para } k = n - 1, n - 2, \dots, 0
$$

Entonces se cumple que:

$$
P(x) = (x - x_0)Q(x) + b_0
$$

donde:
* $b_0 = P(x_0)$ es el **residuo** de dividir $P(x)$ entre $(x - x_0)$.
* $Q(x) = b_n x^{n-1} + b_{n-1} x^{n-2} + \dots + b_2 x + b_1$ es el **cociente** (el polinomio deflacionado cuando $x_0 = r$ es raíz).

### Demostración de $P(x) = (x - x_0)Q(x) + b_0$

Despejando $a_k$ de $b_k = a_k + b_{k+1}x_0$ se tiene $a_k = b_k - b_{k+1}x_0$ (y $a_n = b_n$). Desarrollando $(x - x_0)Q(x) + b_0$:

$$
\begin{aligned}
(x - x_0)\bigl[b_n x^{n-1} + b_{n-1} x^{n-2} + \dots + b_2 x + b_1\bigr] + b_0
&= b_n x^n + (b_{n-1} - b_n x_0)x^{n-1} + \dots + (b_1 - b_2 x_0)x + (b_0 - b_1 x_0) \\
&= a_n x^n + a_{n-1} x^{n-1} + \dots + a_1 x + a_0 = P(x)
\end{aligned}
$$

### Evaluación de $P(x_0)$ y $P'(x_0)$

1. **Evaluación de $P(x_0)$:** Sustituyendo $x = x_0$ en $P(x) = (x - x_0)Q(x) + b_0$:
   $$
   P(x_0) = (x_0 - x_0)Q(x_0) + b_0 = b_0
   $$
2. **Evaluación de $P'(x_0)$:** Derivando respecto a $x$:
   $$
   P'(x) = (x - x_0)Q'(x) + Q(x) \implies P'(x_0) = (x_0 - x_0)Q'(x_0) + Q(x_0) = Q(x_0)
   $$

### Ejemplo de tabla de división sintética (Horner)

Para dividir $P(x) = 3x^4 + 8x^3 - x^2 + 3$ entre $(x - 2)$ ($x_0 = 2$):

| $x_0 = 2$ | $a_4 = 3$ | $a_3 = 8$ | $a_2 = -1$ | $a_1 = 0$ | $a_0 = 3$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| | | $6$ | $28$ | $54$ | $108$ |
| **Coeficientes $b_k$** | $b_4 = 3$ | $b_3 = 14$ | $b_2 = 27$ | $b_1 = 54$ | $b_0 = 111$ |

Por lo tanto, $Q(x) = 3x^3 + 14x^2 + 27x + 54$ y $P(2) = b_0 = 111$.

---

## Algoritmo de Deflación aplicando Müller

A diferencia de Newton-Raphson (que requiere derivadas y puede quedar atrapado sin encontrar raíces complejas si parte de reales), el **método de Müller** permite encontrar tanto raíces reales como complejas en cada paso:

1. Sea `Aux` $= P(x)$ el polinomio actual de grado $n$.
2. **Mientras el grado de `Aux` sea $> 2$:**
   * Se aplica el **método de Müller** a `Aux` usando las tres aproximaciones iniciales $(p_0, p_1, p_2)$ para obtener una raíz $r$.
   * Se almacena la raíz $r$.
   * Se aplica **división sintética (Horner)** a `Aux` entre $(x - r)$ para obtener el polinomio cociente $Q(x)$ de un grado menor.
   * Se actualiza `Aux` $= Q(x)$.
3. **Cuando el grado de `Aux` llega a $2$:**
   * Se aplica directamente la **fórmula general cuadrática** $x = \frac{-b \pm \sqrt{b^2 - 4ac}}{2a}$ sobre `Aux` para obtener las últimas dos raíces (reales o complejas conjugadas).

---

## Ejemplo de aplicación

Obtener todas las raíces del polinomio:

$$
P(x) = x^4 - 5x^3 + 11x^2 - 13x + 6
$$

con puntos iniciales $p_0 = 0, p_1 = 1, p_2 = 2$ y tolerancia $1 \times 10^{-6}$:

1. **Paso 1 (Grado 4 — Müller + Horner):**
   * Al aplicar Müller sobre $P(x)$ se obtiene la raíz $r_1 = 2$.
   * Dividiendo $P(x)$ entre $(x - 2)$ por Horner:
     $$
     Q_1(x) = x^3 - 3x^2 + 5x - 3
     $$
2. **Paso 2 (Grado 3 — Müller + Horner):**
   * Al aplicar Müller sobre $Q_1(x)$ se obtiene la raíz $r_2 = 1$.
   * Dividiendo $Q_1(x)$ entre $(x - 1)$ por Horner:
     $$
     Q_2(x) = x^2 - 2x + 3
     $$
3. **Paso 3 (Grado 2 — Fórmula general):**
   * Resolviendo $x^2 - 2x + 3 = 0$:
     $$
     x = \frac{2 \pm \sqrt{(-2)^2 - 4(1)(3)}}{2} = \frac{2 \pm \sqrt{-8}}{2} = 1 \pm \sqrt{2}\,i \approx 1 \pm 1.414214i
     $$

### Tabla resumen de raíces

| Raíz # | Raíz ($r$) | Grado $P(x)$ | Método | $\vert{}P_{\text{orig}}(r)\vert{}$ |
| :---: | :---: | :---: | :---: | :---: |
| $1$ | $2.000000$ | $4$ | Müller | $0.00\text{e}+00$ |
| $2$ | $1.000000$ | $3$ | Müller | $0.00\text{e}+00$ |
| $3$ | $1.000000 + 1.414214j$ | $2$ | Fórmula general | $0.00\text{e}+00$ |
| $4$ | $1.000000 - 1.414214j$ | $2$ | Fórmula general | $0.00\text{e}+00$ |

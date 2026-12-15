# Aceleración $\Delta^2$ de Aitken y Método de Steffensen

Muchos métodos iterativos (como **Punto Fijo** o **Bisección**) presentan convergencia **lineal**, lo que puede requerir decenas de iteraciones para alcanzar alta precisión. El **método $\Delta^2$ de Aitken** permite acelerar la convergencia de cualquier sucesión $\{p_n\}_{n=0}^{\infty}$ que converge linealmente a un límite $p$, y al aplicarlo de forma iterativa a Punto Fijo produce el **método de Steffensen**, que alcanza **convergencia cuadrática** sin necesidad de calcular derivadas.

---

## Operador diferencia hacia adelante ($\Delta$)

Dada una sucesión $\{p_n\}_{n=0}^{\infty}$, el operador lineal **diferencia hacia adelante** $\Delta$ se define como:

$$
\Delta p_n = p_{n+1} - p_n \qquad (n \ge 0)
$$

Las potencias sucesivas del operador se obtienen recursivamente como $\Delta^k p_n = \Delta(\Delta^{k-1} p_n)$:

* **Segunda diferencia ($\Delta^2$):**
  $$
  \Delta^2 p_n = \Delta(\Delta p_n) = \Delta(p_{n+1} - p_n) = (p_{n+2} - p_{n+1}) - (p_{n+1} - p_n) = p_{n+2} - 2p_{n+1} + p_n
  $$
* **Tercera diferencia ($\Delta^3$):**
  $$
  \Delta^3 p_n = \Delta(p_{n+2} - 2p_{n+1} + p_n) = p_{n+3} - 3p_{n+2} + 3p_{n+1} - p_n
  $$

En general, los coeficientes de $\Delta^k p_n$ coinciden con la $k$-ésima fila del **Triángulo de Pascal** con signos alternantes.

---

## Deducción del método $\Delta^2$ de Aitken

Supongamos que $\{p_n\}$ converge linealmente a $p$, de modo que la razón entre errores consecutivos es aproximadamente constante para $n$ suficientemente grande:

$$
\frac{p_{n+1} - p}{p_n - p} \approx \frac{p_{n+2} - p}{p_{n+1} - p}
$$

Multiplicando en cruz:

$$
(p_{n+1} - p)^2 \approx (p_{n+2} - p)(p_n - p)
$$

$$
p_{n+1}^2 - 2p_{n+1}p + p^2 \approx p_{n+2}p_n - (p_{n+2} + p_n)p + p^2
$$

Cancelando $p^2$ y despejando $p$:

$$
p \approx \frac{p_{n+1}^2 - p_{n+2}p_n}{2p_{n+1} - p_{n+2} - p_n}
$$

### Forma numéricamente estable (evitando cancelación)

Sumando y restando $p_n^2 - 2p_n p_{n+1}$ en el numerador para agrupar el factor $p_n(p_{n+2} - 2p_{n+1} + p_n)$ se obtiene la fórmula estándar de **Aitken**:

$$
\hat{p}_n = p_n - \frac{(p_{n+1} - p_n)^2}{p_{n+2} - 2p_{n+1} + p_n} = p_n - \frac{(\Delta p_n)^2}{\Delta^2 p_n}
$$

Esta forma es superior numéricamente porque calcula la corrección como una perturbación pequeña respecto a $p_n$, reduciendo la pérdida de cifras significativas por cancelación. Si $\{p_n\}$ converge linealmente a $p$, la sucesión acelerada $\{\hat{p}_n\}$ converge más rápido: $\lim_{n\to\infty} \frac{\hat{p}_n - p}{p_n - p} = 0$.

---

## Método de Steffensen (Aitken sobre Punto Fijo)

Al aplicar el paso $\Delta^2$ de Aitken **dentro de cada iteración** de punto fijo $x = g(x)$, realimentando la estimación acelerada como el nuevo punto inicial, se obtiene el **método de Steffensen**:

Para cada iteración $k = 0, 1, 2, \dots$:

1. Partir de $p_0^{(k)}$ y evaluar dos pasos de punto fijo:
   $$
   p_1^{(k)} = g\!\left(p_0^{(k)}\right), \qquad p_2^{(k)} = g\!\left(p_1^{(k)}\right)
   $$
2. Calcular el término acelerado de Aitken:
   $$
   \hat{p}_k = p_0^{(k)} - \frac{\bigl(p_1^{(k)} - p_0^{(k)}\bigr)^2}{p_2^{(k)} - 2p_1^{(k)} + p_0^{(k)}}
   $$
3. Si $\lvert \hat{p}_k - p_0^{(k)}\rvert \le \varepsilon$ (o $\Delta^2 p_0^{(k)} = 0$), detenerse; en caso contrario, actualizar $p_0^{(k+1)} = \hat{p}_k$ y repetir.

> **Propiedad clave:** Si la iteración de punto fijo $p_{n+1} = g(p_n)$ converge linealmente con $g'(p) \neq 1$, el método de Steffensen alcanza **convergencia cuadrática** (al igual que Newton-Raphson), usando únicamente evaluaciones de $g(x)$ sin derivadas.

---

## Ejemplo desarrollado (del apunte)

Hallar la raíz positiva de $f(x) = x^4 + 2x^2 - x - 3 = 0$ aplicando **Steffensen** a la iteración de punto fijo:

$$
x = g(x) = \bigl(3 + x - 2x^2\bigr)^{1/4}, \qquad p_0 = 1.0
$$

| $k$ | $p_0^{(k)}$ | $p_1 = g(p_0)$ | $p_2 = g(p_1)$ | $\hat{p}_k$ (Steffensen) | $\lvert\hat{p}_k - p_0^{(k)}\rvert$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $1.0000000000$ | $1.1892071150$ | $1.0800577527$ | $1.1199884537$ | $1.20 \times 10^{-1}$ |
| $1$ | $1.1199884537$ | $1.1266527236$ | $1.1225608450$ | $1.1241174868$ | $4.13 \times 10^{-3}$ |
| $2$ | $1.1241174868$ | $1.1241264406$ | $1.1241209308$ | $1.1241230297$ | $5.54 \times 10^{-6}$ |
| $3$ | $1.1241230297$ | $1.1241230297$ | $1.1241230297$ | **$1.1241230297$** | **$1.00 \times 10^{-11}$** |

En solo **3–4 iteraciones**, Steffensen converge a la raíz $p \approx 1.1241230297043154$ con precisión cercana a la de máquina, mientras que Punto Fijo clásico requiere más de $30$ iteraciones para alcanzar el mismo nivel de precisión.

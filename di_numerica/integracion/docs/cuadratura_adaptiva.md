# Cuadratura Adaptativa (Simpson 1/3)

El **método de cuadratura adaptativa** aplica la **Regla de Simpson 1/3** de forma recursiva para aproximar $\int_a^b f(x)\,dx$ con una tolerancia máxima $\varepsilon$, refinando automáticamente únicamente los subintervalos donde el error estimado supera el límite deseado.

---

## Deducción del estimador de error

Denotemos por $S(a, b)$ la regla de Simpson 1/3 aplicada al intervalo $[a, b]$ con paso $h = \frac{b - a}{2}$ y punto medio $m = \frac{a + b}{2}$:

$$
\int_a^b f(x)\,dx = S(a, b) - \frac{h^5}{90}\,f^{(4)}(\xi), \qquad \xi \in (a, b)
$$

Si dividimos $[a, b]$ en dos mitades $[a, m]$ y $[m, b]$ y aplicamos Simpson 1/3 en cada una (con nuevo paso $h_2 = \frac{h}{2}$):

$$
\int_a^b f(x)\,dx = S\!\left(a, \frac{a+b}{2}\right) + S\!\left(\frac{a+b}{2}, b\right) - \frac{b - a}{180}\,h_2^4\,f^{(4)}(\tilde{\xi})
$$

Como $b - a = 2h$ y $h_2 = \frac{h}{2}$, el término de error de las dos mitades resulta:

$$
\int_a^b f(x)\,dx = S\!\left(a, \frac{a+b}{2}\right) + S\!\left(\frac{a+b}{2}, b\right) - \frac{h^5}{16 \cdot 90}\,f^{(4)}(\tilde{\xi}) \qquad \text{(I)}
$$

Igualando ambas expresiones y suponiendo que $f^{(4)}(\tilde{\xi}) \approx f^{(4)}(\xi)$:

$$
S\!\left(a, \frac{a+b}{2}\right) + S\!\left(\frac{a+b}{2}, b\right) - S(a, b) \approx -\frac{15}{16}\,\frac{h^5}{90}\,f^{(4)}(\xi)
$$

Tomando valor absoluto y usando $\text{(I)}$:

$$
\left\vert S\!\left(a, \frac{a+b}{2}\right) + S\!\left(\frac{a+b}{2}, b\right) - S(a, b) \right\vert \approx 15 \cdot \text{Error}
$$

Por lo tanto, el **error estimado de la aproximación actual** $I_{\text{actual}} = S(a, m) + S(m, b)$ es:

$$
\varepsilon_{\text{actual}} \approx \frac{\left\vert S(a, m) + S(m, b) - S(a, b) \right\vert}{15}
$$

---

## Representación en árbol binario

El proceso se modela mediante un **árbol binario de subdivisiones**, donde cada nodo almacena:

1. **Inicio de la integral ($a$)** y **Fin de la integral ($b$)**.
2. **Error deseado para el nodo ($\varepsilon_{\text{deseado}}$):** en la raíz es $\varepsilon$, y en cada subdivisión se reparte en partes iguales a sus dos hijos ($\varepsilon_{\text{deseado}} / 2$).
3. **Error de la aproximación actual ($\varepsilon_{\text{actual}}$):** $\frac{|S(a, m) + S(m, b) - S(a, b)|}{15}$.
4. **Aproximación de la integral en el nodo:** $I_{\text{nodo}} = S(a, m) + S(m, b)$.

### Regla de decisión en cada nodo

* **Si $\varepsilon_{\text{actual}} \le \varepsilon_{\text{deseado}}$:** el nodo se **acepta** (hoja del árbol) y aporta $I_{\text{nodo}}$ a la integral total.
* **Si $\varepsilon_{\text{actual}} > \varepsilon_{\text{deseado}}$:** el nodo se **subdivide** en dos nodos hijos: $[a, m]$ y $[m, b]$, cada uno con error deseado $\varepsilon_{\text{deseado}} / 2$.

La integral total $\int_a^b f(x)\,dx$ es la suma de las aproximaciones de todas las **hojas** del árbol.

---

## Ejemplo ilustrativo

Para $f(x) = e^{-4(x - 0.5)^2}$ en $[0, 3]$ con $\varepsilon = 10^{-3}$:

* En el nivel $1$, la rama derecha $[1.5, 3]$ (zona plana) cumple $\varepsilon_{\text{actual}} \approx 1.36 \times 10^{-4} \le 5 \times 10^{-4}$ y se **acepta inmediatamente**.
* La rama izquierda $[0, 1.5]$ (donde está el pico de la función) se subdivide automáticamente hasta el nivel $3$, concentrando las evaluaciones solo donde la curvatura es mayor.
* Resultado final con solo $5$ hojas ($9$ nodos totales): $I \approx 0.81700569$.

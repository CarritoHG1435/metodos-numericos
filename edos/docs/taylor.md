# Método de Taylor de Orden $n$

El método de Euler aproxima la solución de un Problema de Valor Inicial (PVI) truncando la serie de Taylor en el término de primer grado, lo que limita su precisión a orden $O(h)$. El **método de Taylor de orden $n$** generaliza directamente esta idea conservando los términos del desarrollo hasta la potencia $h^n$, logrando un orden de convergencia $O(h^n)$ sin requerir evaluaciones intermedias dentro del paso.

---

## Planteamiento y formulación general (Orden $O(h^n)$)

Consideremos el PVI de primer orden:

$$
y'(t) = f(t, y), \qquad a \le t \le b, \qquad y(a) = \alpha_0
$$

sobre una malla uniforme de $N$ subintervalos con paso $h = \dfrac{b - a}{N}$ y nodos $t_i = a + i h$ ($i = 0, 1, \dots, N$).

Si la solución exacta $y(t)$ es de clase $C^{n+1}[a, b]$, su expansión de Taylor alrededor del nodo $t_i$ evaluada en $t_{i+1} = t_i + h$ es:

$$
y(t_{i+1}) = y(t_i) + h\,y'(t_i) + \frac{h^2}{2!}y''(t_i) + \dots + \frac{h^n}{n!}y^{(n)}(t_i) + \frac{h^{n+1}}{(n+1)!}y^{(n+1)}(\xi_i)
$$

para algún $\xi_i \in (t_i, t_{i+1})$.

Dado que $y'(t) = f(t, y)$, las derivadas sucesivas de $y(t)$ se expresan en términos de las **derivadas totales** de $f(t, y)$ respecto a $t$:

$$
y'(t) = f(t, y), \qquad y''(t) = f'(t, y), \qquad \dots, \qquad y^{(n)}(t) = f^{(n-1)}(t, y)
$$

Sustituyendo estas identidades y truncando el residuo se define el **operador incremental de Taylor de orden $n$**:

$$
T^{(n)}(t, y) = f(t, y) + \frac{h}{2!}f'(t, y) + \frac{h^2}{3!}f''(t, y) + \dots + \frac{h^{n-1}}{n!}f^{(n-1)}(t, y)
$$

Con ello, el **método de Taylor de orden $n$** queda definido por la recurrencia:

$$
w_0 = \alpha_0, \qquad w_{i+1} = w_i + h\,T^{(n)}(t_i, w_i) \qquad (i = 0, 1, \dots, N - 1)
$$

> **Observación:** Para $n = 1$, el operador se reduce a $T^{(1)}(t, y) = f(t, y)$ y se recupera exactamente el **método de Euler**.

---

## Regla de la cadena para derivadas totales

Como $y = y(t)$ es función de $t$, la derivación total de $f(t, y)$ respecto a $t$ exige aplicar la **regla de la cadena** en dos variables, recordando que $\dfrac{dy}{dt} = y'(t) = f(t, y)$:

$$
f'(t, y) = \frac{d}{dt}f\!\bigl(t, y(t)\bigr) = \frac{\partial f}{\partial t} + \frac{\partial f}{\partial y}\frac{dy}{dt} = \frac{\partial f}{\partial t} + \frac{\partial f}{\partial y}\,f(t, y)
$$

Al derivar nuevamente respecto a $t$ mediante la regla del producto y la regla de la cadena (denotando $f_t = \frac{\partial f}{\partial t}$, $f_y = \frac{\partial f}{\partial y}$, etc.), se obtiene la segunda derivada total:

$$
\begin{aligned}
f''(t, y)
&= \frac{\partial f'}{\partial t} + \frac{\partial f'}{\partial y}\,f(t, y) \\[4pt]
&= \bigl(f_{tt} + f_{ty}f + f_y f_t\bigr) + \bigl(f_{ty} + f_{yy}f + f_y^2\bigr)f \\[4pt]
&= f_{tt} + 2f_{ty}f + f_{yy}f^2 + f_y\bigl(f_t + f_y f\bigr)
\end{aligned}
$$

En general, partiendo de $f^{(0)}(t, y) = f(t, y)$, toda derivada total de orden $k \ge 1$ se obtiene mediante la **regla recursiva**:

$$
f^{(k)}(t, y) = \frac{\partial f^{(k-1)}}{\partial t} + \frac{\partial f^{(k-1)}}{\partial y}\,f(t, y)
$$

---

## Error de truncamiento y consideraciones prácticas

### Error local y error global

El **error local de truncamiento** $\tau_{i+1}(h)$ del método de Taylor de orden $n$ se obtiene despejando el residuo de la serie truncada:

$$
\tau_{i+1}(h) = \frac{y(t_{i+1}) - y(t_i)}{h} - T^{(n)}\!\bigl(t_i, y(t_i)\bigr) = \frac{h^n}{(n + 1)!}\,y^{(n+1)}(\xi_i) = O(h^n)
$$

Si $f$ y sus derivadas parciales hasta orden $n$ son continuas y $T^{(n)}(t, y)$ satisface una condición de Lipschitz en $y$, el **error global** $\lvert y(t_i) - w_i\rvert$ también es de orden **$O(h^n)$**.

### Ventajas y limitaciones

* **Ventaja principal:** Permite alcanzar órdenes de precisión arbitrariamente altos ($O(h^2), O(h^4), \dots$) empleando pasos $h$ relativamente grandes cuando las derivadas de $f(t, y)$ son sencillas de calcular.
* **Desventaja principal:** Requiere obtener analítica o simbólicamente las derivadas totales $f', f'', \dots, f^{(n-1)}$. Para funciones $f(t, y)$ no lineales o complejas, la explosión algebraica de derivadas parciales vuelve poco práctico el método manual. Esta dificultad motiva los **métodos de Runge-Kutta**, que reproducen el orden $O(h^n)$ evaluando únicamente $f(t, y)$.

---

## Ejemplo desarrollado

Aproximar la solución del PVI:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5
$$

con paso $h = 0.5$ ($n_{\text{pasos}} = 4$, nodos $t = 0.0,\, 0.5,\, 1.0,\, 1.5,\, 2.0$), aplicando **Taylor de orden $2$** y **Taylor de orden $4$**, y comparar con la solución analítica exacta:

$$
y(t) = (t + 1)^2 - 0.5e^t, \qquad y(2) = 9 - 0.5e^2 \approx 5.30547195
$$

### 1. Derivadas totales simbólicas

Aplicando la regla recursiva $f^{(k)} = \frac{\partial f^{(k-1)}}{\partial t} + \frac{\partial f^{(k-1)}}{\partial y}\,f$ sobre $f(t, y) = y - t^2 + 1$:

* **Orden $0$:** $f(t, y) = y - t^2 + 1$
* **Orden $1$:**
  $$
  f'(t, y) = \frac{\partial f}{\partial t} + \frac{\partial f}{\partial y}f = (-2t) + (1)(y - t^2 + 1) = y - t^2 - 2t + 1
  $$
* **Orden $2$:**
  $$
  f''(t, y) = \frac{\partial f'}{\partial t} + \frac{\partial f'}{\partial y}f = (-2t - 2) + (1)(y - t^2 + 1) = y - t^2 - 2t - 1
  $$
* **Orden $3$:**
  $$
  f'''(t, y) = \frac{\partial f''}{\partial t} + \frac{\partial f''}{\partial y}f = (-2t - 2) + (1)(y - t^2 + 1) = y - t^2 - 2t - 1
  $$

Los operadores incrementales con $h = 0.5$ son:

$$
T^{(2)}(t, y) = f(t, y) + \frac{h}{2}f'(t, y), \qquad T^{(4)}(t, y) = f(t, y) + \frac{h}{2}f'(t, y) + \frac{h^2}{6}f''(t, y) + \frac{h^3}{24}f'''(t, y)
$$

### 2. Cálculo paso a paso de las primeras iteraciones

Partiendo de $t_0 = 0.0$ y $w_0 = 0.5$ para ambos órdenes:

* **Paso $i = 0$ ($t_0 = 0.0 \to t_1 = 0.5$):**
  Evaluamos en $(0.0, 0.5)$:
  $$
  f(0, 0.5) = 1.5, \quad f'(0, 0.5) = 1.5, \quad f''(0, 0.5) = -0.5, \quad f'''(0, 0.5) = -0.5
  $$
  * *Taylor orden $2$:*
    $$
    T^{(2)}(0, 0.5) = 1.5 + \frac{0.5}{2}(1.5) = 1.87500000 \implies w_1^{(2)} = 0.5 + 0.5(1.87500000) = 1.43750000
    $$
  * *Taylor orden $4$:*
    $$
    T^{(4)}(0, 0.5) = 1.5 + \frac{0.5}{2}(1.5) + \frac{0.25}{6}(-0.5) + \frac{0.125}{24}(-0.5) = 1.85156250
    $$
    $$
    w_1^{(4)} = 0.5 + 0.5(1.85156250) = 1.42578125
    $$

* **Paso $i = 1$ ($t_1 = 0.5 \to t_2 = 1.0$):**
  * *Taylor orden $2$* en $(0.5,\, 1.4375)$: $f = 2.1875$, $f' = 1.1875$, luego:
    $$
    T^{(2)} = 2.1875 + 0.25(1.1875) = 2.48437500 \implies w_2^{(2)} = 1.4375 + 0.5(2.48437500) = 2.67968750
    $$
  * *Taylor orden $4$* en $(0.5,\, 1.42578125)$: $f = 2.17578125$, $f' = 1.17578125$, $f'' = -0.82421875$, $f''' = -0.82421875$, luego:
    $$
    T^{(4)} = 2.43109131 \implies w_2^{(4)} = 1.42578125 + 0.5(2.43109131) \approx 2.64132690
    $$

### 3. Tabla comparativa completa ($h = 0.5$)

| $i$ | $t_i$ | $w_i$ (Taylor $2$) | $w_i$ (Taylor $4$) | $y(t_i)$ exacta | Error Taylor $2$ | Error Taylor $4$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0$ | $0.50000000$ | $0.50000000$ | $0.50000000$ | $0.00000000$ | $0.00000000$ |
| $1$ | $0.5$ | $1.43750000$ | $1.42578125$ | $1.42563936$ | $0.01186064$ | $0.00014189$ |
| $2$ | $1.0$ | $2.67968750$ | $2.64132690$ | $2.64085909$ | $0.03882841$ | $0.00046782$ |
| $3$ | $1.5$ | $4.10449219$ | $4.01031232$ | $4.00915546$ | $0.09533672$ | $0.00115685$ |
| $4$ | $2.0$ | **$5.51354980$** | **$5.30801484$** | **$5.30547195$** | **$0.20807785$** | **$0.00254289$** |

Incluso con un paso tan grande como $h = 0.5$, elevar el orden de $2$ a $4$ reduce el error absoluto en $t = 2.0$ de $0.208078$ a $0.002543$ (más de $80$ veces menor).

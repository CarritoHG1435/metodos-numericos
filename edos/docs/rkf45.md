# Método de Runge-Kutta-Fehlberg (RKF45)

En muchos problemas de valor inicial $y' = f(t, y)$, $a \le t \le b$, $y(a) = \alpha_0$, la solución cambia rápidamente en ciertas regiones del dominio y varía suavemente en otras. Usar un tamaño de paso fijo $h$ pequeño en todo $[a, b]$ desperdicia evaluaciones de $f$, mientras que usar un paso grande compromete la precisión. El **método de Runge-Kutta-Fehlberg (RKF45)** resuelve este problema ajustando dinámicamente el paso $h$ para mantener el error local de truncamiento por debajo de una tolerancia $\varepsilon > 0$.

Para lograrlo con el menor costo posible, RKF45 evalúa únicamente **$6$ etapas** $k_1, \dots, k_6$ compartidas por dos fórmulas acopladas (embebidas): una aproximación de **orden $4$** ($w_{i+1}$) y otra de **orden $5$** ($\tilde{w}_{i+1}$).

---

## Deducción del estimador de error y del factor de ajuste $q$

Consideremos un método de un paso de orden $n$:

$$
w_0 = \alpha_0, \qquad w_{i+1} = w_i + h\,\phi(t_i, w_i, h)
$$

cuya solución exacta satisface $y(t_{i+1}) = y(t_i) + h\,\phi\bigl(t_i, y(t_i), h\bigr) + O(h^{n+1})$. Su **error local de truncamiento** es:

$$
\tau_{i+1}(h) = \frac{y(t_{i+1}) - y(t_i)}{h} - \phi\bigl(t_i, y(t_i), h\bigr) = O(h^n)
$$

Supongamos que partimos de un mismo nodo con $w_i \approx y(t_i)$ y disponemos simultáneamente de un segundo método de orden $n + 1$:

$$
\tilde{w}_{i+1} = \tilde{w}_i + h\,\tilde{\phi}(t_i, \tilde{w}_i, h), \qquad \tilde{\tau}_{i+1}(h) = O(h^{n+1})
$$

*(Nota: en la notación $\tilde{\phi}$ o $\phi'$ empleada en el apunte, el símbolo distingue al método de orden superior y no denota derivada).* Tomando $\tilde{w}_i = w_i \approx y(t_i)$, los errores locales satisfacen:

$$
\tau(h) \approx \frac{1}{h}\bigl[y(t_{i+1}) - w_{i+1}\bigr], \qquad \tilde{\tau}(h) \approx \frac{1}{h}\bigl[y(t_{i+1}) - \tilde{w}_{i+1}\bigr]
$$

Sumando y restando $\tilde{w}_{i+1}$ dentro de la expresión de $\tau(h)$:

$$
\tau(h) = \frac{1}{h}\bigl[y(t_{i+1}) - \tilde{w}_{i+1} + \tilde{w}_{i+1} - w_{i+1}\bigr] = \underbrace{\tilde{\tau}(h)}_{O(h^{n+1})} + \frac{1}{h}\bigl[\tilde{w}_{i+1} - w_{i+1}\bigr]
$$

Como $\tilde{\tau}(h) = O(h^{n+1})$ es despreciable frente a $\tau(h) = O(h^n)$ para $h$ pequeño, resulta la estimación computable:

$$
\tau(h) \approx \frac{1}{h}\bigl[\tilde{w}_{i+1} - w_{i+1}\bigr] \implies \lvert \tau(h) \rvert \approx R := \frac{\lvert \tilde{w}_{i+1} - w_{i+1} \rvert}{h} \qquad \text{(I)}
$$

Dado que $\tau(h)$ es de orden $O(h^n)$, existe una constante local $k > 0$ tal que $\lvert \tau(h) \rvert \approx k\,h^n$. Si escalamos el tamaño de paso a $q h$ (con factor $q > 0$) y exigimos que el error local no supere la tolerancia $\varepsilon$:

$$
\lvert \tau(qh) \rvert \approx k(qh)^n = q^n\,(k h^n) \approx q^n R \le \varepsilon \implies q \le \sqrt[n]{\frac{\varepsilon}{R}}
$$

En la práctica (siguiendo a Fehlberg y Burden–Faires), para evitar oscilaciones continuas entre aceptación y rechazo debidas a la aproximación asintótica $\tau(h) \approx k h^n$, se introduce un factor de seguridad conservador de $2$ sobre el estimador de error ($E_{\text{trunc}} \approx 2\lvert \tilde{w}_{i+1} - w_{i+1} \rvert$, equivalente a apuntar a $\varepsilon/2$). Para $n = 4$ (método acoplado RK4/RK5) se obtiene:

$$
q \le \sqrt[4]{\frac{\varepsilon}{2R}} = \sqrt[4]{\frac{1}{2}}\,\sqrt[4]{\frac{\varepsilon}{R}} \approx 0.84\,\sqrt[4]{\frac{\varepsilon}{R}} \qquad \text{(II)}
$$

---

## Etapas $k_1, \dots, k_6$ y fórmulas RK4 / RK5 de Fehlberg

En cada intento de paso desde $(t_i, w_i)$ con tamaño $h$, se evalúan las **$6$ etapas** siguientes:

$$
\begin{aligned}
k_1 &= h\,f(t_i,\; w_i) \\
k_2 &= h\,f\!\left(t_i + \frac{1}{4}h,\; w_i + \frac{1}{4}k_1\right) \\
k_3 &= h\,f\!\left(t_i + \frac{3}{8}h,\; w_i + \frac{3}{32}k_1 + \frac{9}{32}k_2\right) \\
k_4 &= h\,f\!\left(t_i + \frac{12}{13}h,\; w_i + \frac{1932}{2197}k_1 - \frac{7200}{2197}k_2 + \frac{7296}{2197}k_3\right) \\
k_5 &= h\,f\!\left(t_i + h,\; w_i + \frac{439}{216}k_1 - 8k_2 + \frac{3680}{513}k_3 - \frac{845}{4104}k_4\right) \\
k_6 &= h\,f\!\left(t_i + \frac{1}{2}h,\; w_i - \frac{8}{27}k_1 + 2k_2 - \frac{3544}{2565}k_3 + \frac{1859}{4104}k_4 - \frac{11}{40}k_5\right)
\end{aligned}
$$

Con estas mismas seis evaluaciones se forman las dos aproximaciones:

* **Aproximación de orden $4$ (RK4):**
  $$
  w_{i+1} = w_i + \frac{25}{216}k_1 + \frac{1408}{2565}k_3 + \frac{2197}{4104}k_4 - \frac{1}{5}k_5
  $$
* **Aproximación de orden $5$ (RK5):**
  $$
  \tilde{w}_{i+1} = w_i + \frac{16}{135}k_1 + \frac{6656}{12825}k_3 + \frac{28561}{56430}k_4 - \frac{9}{50}k_5 + \frac{2}{55}k_6
  $$

*(Nótese que la suma de los pesos de ambas fórmulas es exactamente $1$.)*

---

## Criterio de aceptación, rechazo y algoritmo adaptativo

Una vez calculados $w_{i+1}$, $\tilde{w}_{i+1}$ y $R = \dfrac{\lvert \tilde{w}_{i+1} - w_{i+1} \rvert}{h}$, el algoritmo estándar (Burden y Faires) decide según la comparación directa entre **$R$ y la tolerancia $\varepsilon$**:

1. **Si $R \le \varepsilon$ (paso aceptado):**
   * Se acepta el nodo $t_{i+1} = t_i + h$ avanzando con la aproximación de orden $4$, es decir $w_{i+1}$ (sin extrapolación local a $\tilde{w}_{i+1}$, ya que el estimador $R$ controla precisamente el error de $w_{i+1}$).
   * Se actualiza el tamaño de paso para la **siguiente** iteración mediante $h_{\text{nuevo}} = q\,h$, donde $q = 0.84\,\sqrt[4]{\dfrac{\varepsilon}{R}}$.
2. **Si $R > \varepsilon$ (paso rechazado):**
   * Se descarta el paso y se **recalcula desde el mismo punto $(t_i, w_i)$** utilizando un paso reducido $h_{\text{nuevo}} = q\,h$.

> **Observación:** Es fundamental formular el criterio de rechazo como **$R > \varepsilon$** y **no** como $q < 1$. Cuando el error estimado cae en el rango $\frac{\varepsilon}{2} < R \le \varepsilon$, el paso ya cumple holgadamente la tolerancia ($R \le \varepsilon$) y debe **aceptarse**; sin embargo, debido al factor de seguridad $0.84 \approx 2^{-1/4}$, la fórmula $\text{(II)}$ produce $q < 1$ para ajustar ligeramente el paso *siguiente* hacia la zona óptima $R \approx 0.5\varepsilon$. Si se rechazara erróneamente cada vez que $q < 1$, se descartarían pasos válidos y el algoritmo podría quedar atrapado en un bucle de reducciones repetidas cerca de $R \approx 0.5\varepsilon$.

### Resguardos numéricos habituales

En una implementación robusta (como la especificada en `edos/rkf45.py`) se añaden cuatro controles estándar:

* **Acotación del factor $q$:** Se restringe $q \in [0.1,\; 4.0]$ para evitar contracciones o expansiones bruscas en un solo paso.
* **Límites del paso:** Se impone $h_{\min} \le h \le h_{\max}$; si un rechazo exige $h < h_{\min}$, el método se detiene advirtiendo que no puede alcanzarse la tolerancia $\varepsilon$ con el paso mínimo permitido.
* **Caso $R = 0$:** Si $\tilde{w}_{i+1} = w_{i+1}$ (por ejemplo, en soluciones polinomiales de grado $\le 4$), se evita la división entre cero fijando directamente $q = 4.0$ (y acotando $h_{\text{nuevo}} \le h_{\max}$).
* **Ajuste al extremo $b$:** Si tras aceptar un paso se tiene $t_{i+1} + h_{\text{nuevo}} > b$, se recorta el último paso exactamente a $h_{\text{nuevo}} = b - t_{i+1}$ para terminar en $t = b$.

---

## Ejemplo desarrollado

Aplicar RKF45 al problema de valor inicial:

$$
y' = y - t^2 + 1, \qquad 0 \le t \le 2, \qquad y(0) = 0.5
$$

con tolerancia $\varepsilon = 10^{-5}$, paso máximo e inicial $h_0 = h_{\text{máx}} = 0.25$ y paso mínimo $h_{\min} = 10^{-5}$. La solución analítica exacta es $y(t) = (t + 1)^2 - 0.5e^t$ ($y(2) = 9 - 0.5e^2 \approx 5.3054720$).

### Desarrollo detallado del Paso 1 ($t_0 = 0$, $w_0 = 0.5$, $h = 0.25$)

Evaluando las $6$ etapas de Fehlberg:

$$
\begin{aligned}
k_1 &= 0.25\,f(0.0,\; 0.5) = 0.25(1.5) = 0.37500000 \\
k_2 &= 0.25\,f\!\left(0.0625,\; 0.5 + \frac{1}{4}(0.375)\right) = 0.25\,f(0.0625,\; 0.59375) = 0.39746094 \\
k_3 &= 0.25\,f\!\left(0.09375,\; 0.5 + \frac{3}{32}k_1 + \frac{9}{32}k_2\right) = 0.25\,f(0.09375,\; 0.64694214) = 0.40953827 \\
k_4 &= 0.25\,f\!\left(\frac{3}{13},\; 0.5 + \frac{1932}{2197}k_1 - \frac{7200}{2197}k_2 + \frac{7296}{2197}k_3\right) = 0.25\,f(0.23076923,\; 0.88724281) = 0.45849709 \\
k_5 &= 0.25\,f\!\left(0.25,\; 0.5 + \frac{439}{216}k_1 - 8k_2 + \frac{3680}{513}k_3 - \frac{845}{4104}k_4\right) = 0.25\,f(0.25,\; 0.92588063) = 0.46584516 \\
k_6 &= 0.25\,f\!\left(0.125,\; 0.5 - \frac{8}{27}k_1 + 2k_2 - \frac{3544}{2565}k_3 + \frac{1859}{4104}k_4 - \frac{11}{40}k_5\right) = 0.25\,f(0.125,\; 0.69754065) = 0.42047891
\end{aligned}
$$

Calculando las aproximaciones RK4 y RK5:

$$
\begin{aligned}
w_1 &= 0.5 + \frac{25}{216}k_1 + \frac{1408}{2565}k_3 + \frac{2197}{4104}k_4 - \frac{1}{5}k_5 = 0.92048860 \\
\tilde{w}_1 &= 0.5 + \frac{16}{135}k_1 + \frac{6656}{12825}k_3 + \frac{28561}{56430}k_4 - \frac{9}{50}k_5 + \frac{2}{55}k_6 = 0.92048705
\end{aligned}
$$

Estimamos el error local y el factor $q$:

$$
R = \frac{\lvert \tilde{w}_1 - w_1 \rvert}{0.25} = \frac{1.5528 \times 10^{-6}}{0.25} \approx 6.211 \times 10^{-6}
$$

Como **$R = 6.211 \times 10^{-6} \le 10^{-5} = \varepsilon$**, el paso se **acepta** y avanzamos a $t_1 = 0.25$ con $w_1 = 0.9204886$ (el valor exacto es $y(0.25) \approx 0.9204873$, error real $1.310 \times 10^{-6}$). Luego calculamos el factor de ajuste para el Paso $2$:

$$
q = 0.84\,\sqrt[4]{\frac{10^{-5}}{6.2111 \times 10^{-6}}} \approx 0.946209 \implies h_{\text{nuevo}} = q\,h \approx 0.946209 \times 0.25 \approx 0.236552
$$

*(Obsérvese cómo en este mismo paso ocurre $\frac{\varepsilon}{2} < R \le \varepsilon$: el paso es válido y se acepta, mientras que $q \approx 0.9462 < 1$ reduce suavemente $h$ para el siguiente paso.)*

### Tabla completa hasta $t = 2$ ($\varepsilon = 10^{-5}$, $h_{\text{máx}} = 0.25$)

| Paso | $t_i$ | $h$ utilizado | $w_{\text{RK4}}$ | $\tilde{w}_{\text{RK5}}$ | $R$ | $q$ | $y(t_i)$ exacta | Error absoluto | Estado |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.0000000$ | — | $0.5000000$ | — | — | — | $0.5000000$ | $0$ | Inicial |
| $1$ | $0.2500000$ | $0.250000$ | $0.9204886$ | $0.9204870$ | $6.211 \times 10^{-6}$ | $0.9462$ | $0.9204873$ | $1.310 \times 10^{-6}$ | Aceptado |
| $2$ | $0.4865522$ | $0.236552$ | $1.3964910$ | $1.3964900$ | $4.487 \times 10^{-6}$ | $1.0263$ | $1.3964884$ | $2.571 \times 10^{-6}$ | Aceptado |
| $3$ | $0.7293332$ | $0.242781$ | $1.9537488$ | $1.9537477$ | $4.272 \times 10^{-6}$ | $1.0390$ | $1.9537446$ | $4.173 \times 10^{-6}$ | Aceptado |
| $4$ | $0.9793332$ | $0.250000$ | $2.5864260$ | $2.5864251$ | $3.775 \times 10^{-6}$ | $1.0717$ | $2.5864198$ | $6.186 \times 10^{-6}$ | Aceptado |
| $5$ | $1.2293332$ | $0.250000$ | $3.2604605$ | $3.2604599$ | $2.438 \times 10^{-6}$ | $1.1954$ | $3.2604520$ | $8.505 \times 10^{-6}$ | Aceptado |
| $6$ | $1.4793332$ | $0.250000$ | $3.9520955$ | $3.9520954$ | $7.219 \times 10^{-7}$ | $1.6205$ | $3.9520844$ | $1.114 \times 10^{-5}$ | Aceptado |
| $7$ | $1.7293332$ | $0.250000$ | $4.6308268$ | $4.6308272$ | $1.482 \times 10^{-6}$ | $1.3539$ | $4.6308127$ | $1.409 \times 10^{-5}$ | Aceptado |
| $8$ | $1.9793332$ | $0.250000$ | $5.2574861$ | $5.2574871$ | $4.311 \times 10^{-6}$ | $1.0366$ | $5.2574687$ | $1.732 \times 10^{-5}$ | Aceptado |
| $9$ | $2.0000000$ | $0.020667$ | **$5.3054896$** | $5.3054896$ | $4.049 \times 10^{-10}$ | — | **$5.3054720$** | **$1.768 \times 10^{-5}$** | Aceptado |

Con $\varepsilon = 10^{-5}$ y $h_{\text{máx}} = 0.25$, RKF45 completa el intervalo $[0, 2]$ en **$9$ pasos aceptados y $0$ rechazos**, alcanzando en $t = 2.0$ la aproximación $w_9 = 5.3054896$ con error global $\lvert y(2) - w_9 \rvert \approx 1.768 \times 10^{-5}$ (más de $6$ veces menor que el error de RK4 con $h = 0.2$). En el paso $9$, el tamaño de paso se recorta automáticamente de $0.25$ a $2.0 - 1.9793332 = 0.020667$ para aterrizar exactamente en $b = 2$.

### Subcaso ilustrativo de rechazo de paso ($\varepsilon = 10^{-6}$)

Si sobre el mismo PVI se exige una tolerancia diez veces más estricta ($\varepsilon = 10^{-6}$) manteniendo $h_0 = 0.25$:

1. **Primer intento ($t_0 = 0$, $h = 0.25$):** Los valores de $k_1 \dots k_6$, $w_1$, $\tilde{w}_1$ y $R \approx 6.211 \times 10^{-6}$ son idénticos, pero ahora **$R > 10^{-6} = \varepsilon$**, por lo que el paso es **rechazado**.
2. **Recálculo desde $(0, 0.5)$:** Con $q = 0.84\,\sqrt[4]{10^{-6} / (6.2111 \times 10^{-6})} \approx 0.532092$, se reduce el paso a $h_{\text{nuevo}} = q\,h \approx 0.532092 \times 0.25 \approx 0.133023$. Al reevaluar las $6$ etapas con $h_{\text{nuevo}}$ en precisión completa ($h \approx 0.133023$), se obtiene $w_1 = 0.7126032$, $\tilde{w}_1 = 0.7126031$ y $R \approx 5.226 \times 10^{-7} \le 10^{-6}$, por lo que este nuevo intento es **aceptado** (error real $\approx 6.403 \times 10^{-8}$).

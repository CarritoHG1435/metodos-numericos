# Punto Flotante (IEEE 754) y Errores Numéricos

En una computadora digital, los números reales se representan con una cantidad **finita de bits**. Esto impide almacenar exactamente casi cualquier número real (incluso decimales sencillos como $0.1_{10} = 0.0001100110011\dots_2$) e introduce **errores de redondeo** que se propagan a lo largo de los cálculos numéricos.

---

## Estándar IEEE 754 (32 y 64 bits)

Un número de punto flotante binario normalizado se codifica mediante tres campos: **signo** $s$, **exponente sesgado** $c$ y **mantisa (fracción)** $f$:

$$
x = (-1)^s \times (1.f)_2 \times 2^{c - \text{bias}}
$$

| Parámetro | Precisión simple (`float32`) | Precisión doble (`float64`) |
| :--- | :---: | :---: |
| **Bits totales** | $32$ bits | $64$ bits |
| **Bit de signo ($s$)** | $1$ bit | $1$ bit |
| **Bits de exponente ($c$)** | $8$ bits ($\text{bias} = 127$) | $11$ bits ($\text{bias} = 1023$) |
| **Bits de mantisa ($f$)** | $23$ bits (+ $1$ implícito) | $52$ bits (+ $1$ implícito) |
| **Épsilon de máquina ($\varepsilon_{\text{maq}}$)** | $2^{-23} \approx 1.19 \times 10^{-7}$ | $2^{-52} \approx 2.22 \times 10^{-16}$ |
| **Rango aproximado normalizado** | $1.18 \times 10^{-38}$ a $3.40 \times 10^{38}$ | $2.23 \times 10^{-308}$ a $1.80 \times 10^{308}$ |

### Casos especiales del exponente $c$

* **$0 < c < c_{\max}$ (Normalizado):** incluye el bit implícito $1$ antes del punto binario: $(-1)^s (1.f)_2 \times 2^{c - \text{bias}}$.
* **$c = 0,\; f = 0$:** representa $+0$ ($s=0$) o $-0$ ($s=1$).
* **$c = 0,\; f \neq 0$ (Subnormal):** elimina el bit implícito para llenar el hueco cerca de cero: $(-1)^s (0.f)_2 \times 2^{1 - \text{bias}}$.
* **$c = c_{\max},\; f = 0$:** representa $+\infty$ o $-\infty$ (desbordamiento / *overflow*).
* **$c = c_{\max},\; f \neq 0$:** representa `NaN` (*Not a Number*, ej. $0/0$ o $\infty - \infty$).

---

## Medidas de error y cifras significativas

Sea $p$ el valor verdadero (exacto) y $p^*$ una aproximación:

* **Error absoluto:**
  $$
  E_{\text{abs}} = \lvert p - p^* \rvert
  $$
* **Error relativo** (si $p \neq 0$):
  $$
  E_{\text{rel}} = \frac{\lvert p - p^* \rvert}{\lvert p \rvert}, \qquad E_{\%} = E_{\text{rel}} \times 100\%
  $$
* **Cifras significativas:** se dice que $p^*$ aproxima a $p$ con **$t$ dígitos significativos** si $t$ es el mayor entero no negativo tal que:
  $$
  \frac{\lvert p - p^* \rvert}{\lvert p \rvert} \le 5 \times 10^{-t}
  $$

---

## Aritmética decimal de $k$ dígitos (corte vs. redondeo)

Todo número real distinto de cero puede escribirse en forma decimal normalizada:

$$
y = \pm 0.d_1 d_2 \dots d_k d_{k+1} \dots \times 10^n, \qquad 1 \le d_1 \le 9
$$

* **Corte (truncamiento) a $k$ dígitos:** se descartan $d_{k+1}, d_{k+2}, \dots$, garantizando $E_{\text{rel}} < 10^{-k+1}$.
* **Redondeo a $k$ dígitos:** se suma $1$ a $d_k$ si $d_{k+1} \ge 5$, reduciendo a la mitad la cota de error: $E_{\text{rel}} \le 0.5 \times 10^{-k+1}$.

> **Cancelación catastrófica:** al restar dos números casi iguales que ya contienen errores de redondeo, los dígitos más significativos coinciden y se anulan, amplificando drásticamente el error relativo del resultado.

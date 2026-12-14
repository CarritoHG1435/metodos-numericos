# Extrapolación de Richardson (con fórmula de 2 puntos)

Si un método numérico $M(h)$ tiene un término de error expresable como una serie de potencias del paso $h$:

$$
E(h) = \text{VR} - M(h) = \sum_{m = 1}^{\infty} k_m h^m = k_1 h + k_2 h^2 + k_3 h^3 + \dots
$$

podemos obtener una aproximación de mayor orden aplicando **extrapolación de Richardson**, combinando evaluaciones realizadas con pasos $h, h/2, h/4, \dots$ para cancelar sucesivamente los términos dominantes del error.

---

## Deducción paso a paso (fórmula de 2 puntos, orden $O(h)$)

Tomando el método de derivación de **2 puntos** (progresiva o regresiva):

$$
M(h) = f'(x_0) \approx \frac{f(x_0 + h) - f(x_0)}{h}
$$

su expansión de error tiene todas las potencias consecutivas de $h$:

$$
\text{VR} - M(h) = k_1 h + k_2 h^2 + k_3 h^3 + \dots \qquad \text{(1)}
$$

Evaluando el mismo método en $h/2$ y multiplicando ambos lados por $2$:

$$
2\,\text{VR} - 2M\!\left(\frac{h}{2}\right) = k_1 h + k_2 \frac{h^2}{2} + k_3 \frac{h^3}{4} + \dots \qquad \text{(2)}
$$

Restando $\text{(2)} - \text{(1)}$, el término dominante $k_1 h$ se elimina:

$$
\text{VR} = 2M\!\left(\frac{h}{2}\right) - M(h) + O(h^2) = M\!\left(\frac{h}{2}\right) + \frac{M(h/2) - M(h)}{1} + O(h^2)
$$

Definiendo $M_1(h) = M(h/2) + \frac{M(h/2) - M(h)}{1}$, su error empieza ahora en $O(h^2)$:

$$
\text{VR} - M_1(h) = k_2' h^2 + k_3' h^3 + k_4' h^4 + \dots \qquad \text{(I)}
$$

$$
\text{VR} - M_1\!\left(\frac{h}{2}\right) = k_2' \frac{h^2}{4} + k_3' \frac{h^3}{8} + k_4' \frac{h^4}{16} + \dots \qquad \text{(II)}
$$

Aplicando $4\,\text{(II)} - \text{(I)}$ se cancela $k_2' h^2$:

$$
\text{VR} = M_1\!\left(\frac{h}{2}\right) + \frac{M_1(h/2) - M_1(h)}{3} + O(h^3)
$$

Repitiendo el procedimiento en cada nivel se cancelan sucesivamente $O(h^3)$ ($\div 7$), $O(h^4)$ ($\div 15$), etc.

---

## Formulación matricial (Matriz $N$)

El proceso se organiza en una **matriz triangular inferior** $N$ de tamaño $n \times n$:

* **Filas ($i = 0, 1, \dots, n - 1$):** corresponden a reducir el paso a la mitad: $h_i = \dfrac{h}{2^i}$.
* **Columna $0$ ($j = 0$):** evaluaciones del método de 2 puntos:
  $$
  N_{i, 0} = M\!\left(\frac{h}{2^i}\right)
  $$
* **Columnas extrapoladas ($j = 1, 2, \dots, n - 1$ y $i = j, \dots, n - 1$):**
  $$
  N_{i, j} = N_{i, j - 1} + \frac{N_{i, j - 1} - N_{i - 1, j - 1}}{2^j - 1}
  $$

| Fila $i$ | Paso $h_i$ | $j = 0\;\;O(h)$ | $j = 1\;\;O(h^2)$ $(\div 1)$ | $j = 2\;\;O(h^3)$ $(\div 3)$ | $j = 3\;\;O(h^4)$ $(\div 7)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $h$ | $N_{0,0}$ | | | |
| $1$ | $h/2$ | $N_{1,0}$ | $N_{1,1}$ | | |
| $2$ | $h/4$ | $N_{2,0}$ | $N_{2,1}$ | $N_{2,2}$ | |
| $3$ | $h/8$ | $N_{3,0}$ | $N_{3,1}$ | $N_{3,2}$ | **$N_{3,3}$** |

La aproximación final de orden $O(h^n)$ es el elemento $N_{n-1, n-1}$ en la esquina inferior derecha.

---

## Consideraciones prácticas

1. **Tamaño de paso inicial $h$:** Conviene elegir $0 < h < 1$ para que el término lineal $k_1 h$ sea efectivamente el que más contribuye en la serie de error.
2. **Suavidad de $f(x)$:** La función debe ser suficientemente derivable cerca de $x_0$ para que la expansión en serie de potencias sea válida.
3. **Error de redondeo:** Si $n$ es muy grande, $h / 2^i$ se vuelve extremadamente pequeño y la resta $f(x_0 + h_i) - f(x_0)$ pierde precisión por cancelación en punto flotante.

---

## Ejemplo desarrollado (del apunte)

Obtener una aproximación a $f'(0.5)$ para $f(x) = 3x\cos(x)$ con $h = 0.1$ y error máximo de $0.0001$ aplicando Extrapolación de Richardson con el método de **2 puntos progresiva** ($n = 4$):

* Derivada analítica: $f'(x) = 3\cos(x) - 3x\operatorname{sen}(x) \implies f'(0.5) \approx 1.913609378$.

| $i$ | $h_i$ | $N_{i, 0}\;\;O(h)$ | $N_{i, 1}\;\;O(h^2)$ $(\div 1)$ | $N_{i, 2}\;\;O(h^3)$ $(\div 3)$ | $N_{i, 3}\;\;O(h^4)$ $(\div 7)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0.1$ | $1.692303$ | — | — | — |
| $1$ | $0.05$ | $1.805832$ | $1.919362$ | — | — |
| $2$ | $0.025$ | $1.860455$ | $1.915077$ | $1.913648$ | — |
| $3$ | $0.0125$ | $1.887217$ | $1.913980$ | $1.913614$ | **$1.913609220$** |

Tras $n = 4$ niveles ($h = 0.0125$) se obtiene $f'(0.5) \approx 1.913609220$ (error absoluto $\approx 1.58 \times 10^{-7} < 0.0001$).

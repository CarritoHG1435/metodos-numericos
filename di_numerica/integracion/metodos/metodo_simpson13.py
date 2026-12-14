import sys
from pathlib import Path
import numpy as np
import pandas as pd
import sympy as sp

try:
    from interpolacion.metodos.metodo_lagrange import lagrange
except ImportError:
    _ROOT = Path(__file__).resolve().parents[3]
    if str(_ROOT) not in sys.path:
        sys.path.insert(0, str(_ROOT))
    from interpolacion.metodos.metodo_lagrange import lagrange


MAX_BLOQUES_SIMBOLICOS = 12


def evaluar_lagrange_num(nodos_x, nodos_y, x_vals):
    """Evalúa el polinomio interpolante de Lagrange en forma factorizada (estable en NumPy)."""
    x_arr = np.asarray(x_vals, dtype=float)
    y_out = np.zeros_like(x_arr, dtype=float)
    n = len(nodos_x)
    for i in range(n):
        termino = np.ones_like(x_arr, dtype=float)
        for j in range(n):
            if i != j:
                termino *= (x_arr - nodos_x[j]) / (nodos_x[i] - nodos_x[j])
        y_out += nodos_y[i] * termino
    return y_out


def integral_referencia(f, a, b, paneles=16):
    """Calcula una integral de referencia de alta precisión mediante cuadratura de Gauss-Legendre compuesta."""
    nodos_ref, pesos_ref = np.polynomial.legendre.leggauss(32)
    bordes = np.linspace(float(a), float(b), paneles + 1)
    total = 0.0
    for i in range(paneles):
        lo, hi = bordes[i], bordes[i + 1]
        mid = 0.5 * (hi + lo)
        half = 0.5 * (hi - lo)
        xs_eval = mid + half * nodos_ref
        ys_eval = f(xs_eval)
        if np.ndim(ys_eval) == 0:
            ys_eval = np.full_like(xs_eval, float(ys_eval), dtype=float)
        ys_eval = np.asarray(ys_eval, dtype=float)
        if not np.all(np.isfinite(ys_eval)):
            return None
        total += float(half * np.dot(pesos_ref, ys_eval))
    return float(total)


def _construir_resultado_simpson13(xs, ys, h):
    n = len(xs) - 1
    num_bloques = n // 2
    es_compuesta = num_bloques > 1

    pesos = []
    for i in range(n + 1):
        if i == 0 or i == n:
            pesos.append(1)
        elif i % 2 == 1:
            pesos.append(4)
        else:
            pesos.append(2)

    integral = (h / 3.0) * sum(w * y for w, y in zip(pesos, ys))

    bloques = []
    filas_bloques = []
    calcular_pol = num_bloques <= MAX_BLOQUES_SIMBOLICOS

    for j in range(num_bloques):
        i0 = 2 * j
        sub_x = xs[i0:i0 + 3]
        sub_y = ys[i0:i0 + 3]
        area = (h / 3.0) * (sub_y[0] + 4.0 * sub_y[1] + sub_y[2])
        pol = sp.expand(lagrange(sub_x, sub_y)) if calcular_pol else None
        etiqueta = f"S_{i0}"
        bloques.append({
            "indice": j,
            "etiqueta": etiqueta,
            "x_inicio": sub_x[0],
            "x_fin": sub_x[2],
            "nodos_x": sub_x,
            "nodos_y": sub_y,
            "area": float(area),
            "polinomio": pol,
        })
        filas_bloques.append({
            "Bloque": etiqueta,
            "Subintervalo": f"[{sub_x[0]:g}, {sub_x[2]:g}]",
            "Nodos": f"x{i0}, x{i0 + 1}, x{i0 + 2}",
            "Área parcial": float(area),
        })

    df_nodos = pd.DataFrame({
        "i": list(range(n + 1)),
        "xᵢ": xs,
        "f(xᵢ)": ys,
        "Peso": pesos,
        "Peso · f(xᵢ)": [w * y for w, y in zip(pesos, ys)],
    })
    df_bloques = pd.DataFrame(filas_bloques)

    return {
        "integral": float(integral),
        "a": float(xs[0]),
        "b": float(xs[-1]),
        "n": int(n),
        "h": float(h),
        "es_compuesta": es_compuesta,
        "num_bloques": int(num_bloques),
        "xs": xs,
        "ys": ys,
        "pesos": pesos,
        "bloques": bloques,
        "df_nodos": df_nodos,
        "df_bloques": df_bloques,
    }


def simpson13(f, a, b, n=2):
    """
    Aproxima la integral definida de f(x) en [a, b] usando la Regla de Simpson 1/3
    (simple si n = 2, compuesta si n = 2k con k > 1), construyendo la parábola
    interpolante de Lagrange P2(x) en cada bloque de 3 nodos.
    """
    a, b = float(a), float(b)
    if a >= b:
        raise ValueError("El límite inferior a debe ser estrictamente menor que el límite superior b.")
    if not isinstance(n, (int, np.integer)) or int(n) < 2 or int(n) % 2 != 0:
        raise ValueError("Para Simpson 1/3 el número de subintervalos n debe ser un entero par (n = 2k, n ≥ 2).")

    n = int(n)
    h = (b - a) / n
    xs = [a + i * h for i in range(n + 1)]
    ys = [float(f(xi)) for xi in xs]
    if not all(np.isfinite(ys)):
        raise ValueError("La función produjo valores no finitos en alguno de los nodos.")

    return _construir_resultado_simpson13(xs, ys, h)


def simpson13_tabla(xs, ys):
    """Aproxima la integral sobre una tabla de puntos igualmente espaciados usando Simpson 1/3."""
    if len(xs) != len(ys):
        raise ValueError("Las listas de x y f(x) deben tener la misma longitud.")
    n = len(xs) - 1
    if n < 2 or n % 2 != 0:
        raise ValueError(
            f"Simpson 1/3 requiere un número PAR de subintervalos (cantidad impar de puntos ≥ 3). "
            f"Actualmente hay {len(xs)} puntos ({n} subintervalos)."
        )

    pares = sorted(zip([float(v) for v in xs], [float(v) for v in ys]), key=lambda p: p[0])
    xs_ord = [p[0] for p in pares]
    ys_ord = [p[1] for p in pares]

    if len(set(xs_ord)) != len(xs_ord):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    diffs = np.diff(xs_ord)
    h = float(diffs[0])
    if h <= 0 or not np.allclose(diffs, h, rtol=1e-3, atol=1e-6):
        raise ValueError("Los nodos xᵢ deben estar igualmente espaciados (paso h constante).")

    return _construir_resultado_simpson13(xs_ord, ys_ord, h)


if __name__ == "__main__":
    f = lambda x: np.sin(x)
    res_simple = simpson13(f, 0, np.pi, n=2)
    res_comp = simpson13(f, 0, np.pi, n=6)
    print(f"Simpson 1/3 simple (n=2):    {res_simple['integral']:.6f} | P2(x) = {res_simple['bloques'][0]['polinomio']}")
    print(f"Simpson 1/3 compuesta (n=6): {res_comp['integral']:.6f} (exacta = 2.000000)")

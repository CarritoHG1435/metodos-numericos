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


def _construir_resultado_trapecio(xs, ys, h):
    n = len(xs) - 1
    es_compuesta = n > 1

    pesos = [1] + [2] * (n - 1) + [1] if n >= 2 else [1, 1]
    integral = (h / 2.0) * sum(w * y for w, y in zip(pesos, ys))

    bloques = []
    filas_bloques = []
    calcular_pol = n <= MAX_BLOQUES_SIMBOLICOS

    for i in range(n):
        sub_x = [xs[i], xs[i + 1]]
        sub_y = [ys[i], ys[i + 1]]
        area = (h / 2.0) * (sub_y[0] + sub_y[1])
        pol = sp.expand(lagrange(sub_x, sub_y)) if calcular_pol else None
        etiqueta = f"I_{i}"
        bloques.append({
            "indice": i,
            "etiqueta": etiqueta,
            "x_inicio": sub_x[0],
            "x_fin": sub_x[1],
            "nodos_x": sub_x,
            "nodos_y": sub_y,
            "area": float(area),
            "polinomio": pol,
        })
        filas_bloques.append({
            "Bloque": etiqueta,
            "Subintervalo": f"[{sub_x[0]:g}, {sub_x[1]:g}]",
            "f(xᵢ)": sub_y[0],
            "f(xᵢ₊₁)": sub_y[1],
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
        "num_bloques": int(n),
        "xs": xs,
        "ys": ys,
        "pesos": pesos,
        "bloques": bloques,
        "df_nodos": df_nodos,
        "df_bloques": df_bloques,
    }


def trapecio(f, a, b, n=1):
    """
    Aproxima la integral definida de f(x) en [a, b] usando la Regla del Trapecio
    (simple si n = 1, compuesta si n > 1), construyendo el polinomio interpolante
    de Lagrange de grado 1 en cada subintervalo.
    """
    a, b = float(a), float(b)
    if a >= b:
        raise ValueError("El límite inferior a debe ser estrictamente menor que el límite superior b.")
    if not isinstance(n, (int, np.integer)) or int(n) < 1:
        raise ValueError("El número de subintervalos n debe ser un entero mayor o igual a 1.")

    n = int(n)
    h = (b - a) / n
    xs = [a + i * h for i in range(n + 1)]
    ys = [float(f(xi)) for xi in xs]
    if not all(np.isfinite(ys)):
        raise ValueError("La función produjo valores no finitos en alguno de los nodos.")

    return _construir_resultado_trapecio(xs, ys, h)


def trapecio_tabla(xs, ys):
    """Aproxima la integral sobre una tabla de puntos igualmente espaciados usando la Regla del Trapecio."""
    if len(xs) != len(ys):
        raise ValueError("Las listas de x y f(x) deben tener la misma longitud.")
    if len(xs) < 2:
        raise ValueError("Se requieren al menos 2 puntos (n ≥ 1 subintervalo) para la Regla del Trapecio.")

    pares = sorted(zip([float(v) for v in xs], [float(v) for v in ys]), key=lambda p: p[0])
    xs_ord = [p[0] for p in pares]
    ys_ord = [p[1] for p in pares]

    if len(set(xs_ord)) != len(xs_ord):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    diffs = np.diff(xs_ord)
    h = float(diffs[0])
    if h <= 0 or not np.allclose(diffs, h, rtol=1e-3, atol=1e-6):
        raise ValueError("Los nodos xᵢ deben estar igualmente espaciados (paso h constante).")

    return _construir_resultado_trapecio(xs_ord, ys_ord, h)


if __name__ == "__main__":
    f = lambda x: np.sin(x)
    res_simple = trapecio(f, 0, np.pi, n=1)
    res_comp = trapecio(f, 0, np.pi, n=6)
    print(f"Trapecio simple (n=1):    {res_simple['integral']:.6f} | P1(x) = {res_simple['bloques'][0]['polinomio']}")
    print(f"Trapecio compuesta (n=6): {res_comp['integral']:.6f} (exacta = 2.000000)")

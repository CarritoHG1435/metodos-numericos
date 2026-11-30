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


FORMULAS_2_PUNTOS = {
    "progresiva": {
        "nombre": "Progresiva (hacia adelante)",
        "formula_latex": r"f'(x_0) \approx \frac{f(x_0 + h) - f(x_0)}{h}",
        "error_latex": r"E = -\frac{h}{2}\,f''(\xi)",
        "desplazamientos": [0, 1],
        "indice_objetivo": 0,
    },
    "regresiva": {
        "nombre": "Regresiva (hacia atrás)",
        "formula_latex": r"f'(x_0) \approx \frac{f(x_0) - f(x_0 - h)}{h}",
        "error_latex": r"E = \frac{h}{2}\,f''(\xi)",
        "desplazamientos": [-1, 0],
        "indice_objetivo": 1,
    },
}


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


def _construir_resultado(nodos_x, nodos_y, h, tipo):
    info = FORMULAS_2_PUNTOS[tipo]
    f0, f1 = float(nodos_y[0]), float(nodos_y[1])
    aprox = (f1 - f0) / h

    pol = sp.expand(lagrange(nodos_x, nodos_y))
    dpol = sp.diff(pol, sp.Symbol("x"))
    idx = info["indice_objetivo"]

    return {
        "x0": float(nodos_x[idx]),
        "f0": float(nodos_y[idx]),
        "h": float(h),
        "tipo": tipo,
        "nombre_formula": info["nombre"],
        "formula_latex": info["formula_latex"],
        "error_latex": info["error_latex"],
        "nodos_x": [float(v) for v in nodos_x],
        "nodos_y": [float(v) for v in nodos_y],
        "indice_objetivo": idx,
        "derivada": float(aprox),
        "polinomio": pol,
        "derivada_polinomio": dpol,
    }


def derivada_2_puntos(f, x0, h, tipo="progresiva"):
    """
    Aproxima f'(x0) mediante la fórmula de 2 puntos (progresiva o regresiva),
    construyendo además el polinomio interpolante de Lagrange de grado 1 asociado.
    """
    h = float(h)
    x0 = float(x0)
    if h <= 0 or not np.isfinite(h):
        raise ValueError("El tamaño de paso h debe ser estrictamente positivo y finito.")
    if tipo not in FORMULAS_2_PUNTOS:
        raise ValueError("Tipo inválido. Usa 'progresiva' o 'regresiva'.")

    desp = FORMULAS_2_PUNTOS[tipo]["desplazamientos"]
    nodos_x = [x0 + k * h for k in desp]
    nodos_y = [float(f(xi)) for xi in nodos_x]
    if not all(np.isfinite(nodos_y)):
        raise ValueError("La función produjo valores no finitos en alguno de los nodos.")

    return _construir_resultado(nodos_x, nodos_y, h, tipo)


def derivada_2_puntos_tabla(xs, ys, preferencia_interior="progresiva"):
    """
    Calcula f'(x_i) para todos los nodos de una tabla igualmente espaciada
    usando fórmulas de 2 puntos (progresiva y regresiva).
    """
    if len(xs) != len(ys):
        raise ValueError("Las listas de x y f(x) deben tener la misma longitud.")
    if len(xs) < 2:
        raise ValueError("Se requieren al menos 2 puntos para aplicar la fórmula de 2 puntos.")
    if preferencia_interior not in FORMULAS_2_PUNTOS:
        raise ValueError("Preferencia inválida. Usa 'progresiva' o 'regresiva'.")

    pares = sorted(zip([float(v) for v in xs], [float(v) for v in ys]), key=lambda p: p[0])
    xs_ord = [p[0] for p in pares]
    ys_ord = [p[1] for p in pares]

    if len(set(xs_ord)) != len(xs_ord):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    diffs = np.diff(xs_ord)
    h = float(diffs[0])
    if h <= 0 or not np.allclose(diffs, h, rtol=1e-3, atol=1e-6):
        raise ValueError("Los nodos xᵢ deben estar igualmente espaciados (paso h constante).")

    m = len(xs_ord)
    filas = []
    detalles = []
    for i in range(m):
        if i == 0:
            tipo = "progresiva"
            sub_x = xs_ord[0:2]
            sub_y = ys_ord[0:2]
        elif i == m - 1:
            tipo = "regresiva"
            sub_x = xs_ord[m - 2:m]
            sub_y = ys_ord[m - 2:m]
        else:
            tipo = preferencia_interior
            if tipo == "progresiva":
                sub_x = xs_ord[i:i + 2]
                sub_y = ys_ord[i:i + 2]
            else:
                sub_x = xs_ord[i - 1:i + 1]
                sub_y = ys_ord[i - 1:i + 1]

        res = _construir_resultado(sub_x, sub_y, h, tipo)
        detalles.append(res)
        filas.append({
            "i": i,
            "xᵢ": xs_ord[i],
            "f(xᵢ)": ys_ord[i],
            "Fórmula": res["nombre_formula"],
            "f'(xᵢ) aprox.": res["derivada"],
        })

    return pd.DataFrame(filas), detalles


if __name__ == "__main__":
    f = lambda x: np.sin(x)
    res = derivada_2_puntos(f, x0=0.5, h=0.1, tipo="progresiva")
    print(f"Fórmula: {res['nombre_formula']}")
    print(f"P1(x) = {res['polinomio']}")
    print(f"f'(0.5) aprox = {res['derivada']:.6f} (exacta = {np.cos(0.5):.6f})")

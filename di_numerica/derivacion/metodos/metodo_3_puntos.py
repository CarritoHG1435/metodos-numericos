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


FORMULAS_3_PUNTOS = {
    "extremo_izq": {
        "nombre": "Extremo izquierdo (progresiva en x₀)",
        "formula_latex": r"f'(x_0) \approx \frac{1}{2h}\bigl[-3f(x_0) + 4f(x_0 + h) - f(x_0 + 2h)\bigr]",
        "error_latex": r"E(x_0) = \frac{h^2}{3}\,f'''(\xi)",
        "desplazamientos": [0, 1, 2],
        "coeficientes": [-3.0, 4.0, -1.0],
        "indice_objetivo": 0,
    },
    "centrada": {
        "nombre": "Centrada (punto medio x₁)",
        "formula_latex": r"f'(x_1) \approx \frac{1}{2h}\bigl[-f(x_1 - h) + f(x_1 + h)\bigr]",
        "error_latex": r"E(x_1) = -\frac{h^2}{6}\,f'''(\xi)",
        "desplazamientos": [-1, 0, 1],
        "coeficientes": [-1.0, 0.0, 1.0],
        "indice_objetivo": 1,
    },
    "extremo_der": {
        "nombre": "Extremo derecho (regresiva en x₂)",
        "formula_latex": r"f'(x_2) \approx \frac{1}{2h}\bigl[f(x_2 - 2h) - 4f(x_2 - h) + 3f(x_2)\bigr]",
        "error_latex": r"E(x_2) = \frac{h^2}{3}\,f'''(\xi)",
        "desplazamientos": [-2, -1, 0],
        "coeficientes": [1.0, -4.0, 3.0],
        "indice_objetivo": 2,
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
    info = FORMULAS_3_PUNTOS[tipo]
    coefs = info["coeficientes"]
    aprox = sum(c * float(y) for c, y in zip(coefs, nodos_y)) / (2.0 * h)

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


def derivada_3_puntos(f, x0, h, tipo="centrada"):
    """
    Aproxima f'(x0) mediante la fórmula de 3 puntos (extremo_izq, centrada o extremo_der),
    construyendo además el polinomio interpolante de Lagrange de grado 2 asociado.
    """
    h = float(h)
    x0 = float(x0)
    if h <= 0 or not np.isfinite(h):
        raise ValueError("El tamaño de paso h debe ser estrictamente positivo y finito.")
    if tipo not in FORMULAS_3_PUNTOS:
        raise ValueError("Tipo inválido. Usa 'extremo_izq', 'centrada' o 'extremo_der'.")

    desp = FORMULAS_3_PUNTOS[tipo]["desplazamientos"]
    nodos_x = [x0 + k * h for k in desp]
    nodos_y = [float(f(xi)) for xi in nodos_x]
    if not all(np.isfinite(nodos_y)):
        raise ValueError("La función produjo valores no finitos en alguno de los nodos.")

    return _construir_resultado(nodos_x, nodos_y, h, tipo)


def derivada_3_puntos_tabla(xs, ys):
    """
    Calcula f'(x_i) para todos los nodos de una tabla igualmente espaciada
    aplicando en cada punto la fórmula de 3 puntos de mayor precisión disponible
    (centrada en nodos interiores, extremos en las fronteras).
    """
    if len(xs) != len(ys):
        raise ValueError("Las listas de x y f(x) deben tener la misma longitud.")
    if len(xs) < 3:
        raise ValueError("Se requieren al menos 3 puntos para aplicar la fórmula de 3 puntos.")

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
            tipo = "extremo_izq"
            sub_x = xs_ord[0:3]
            sub_y = ys_ord[0:3]
        elif i == m - 1:
            tipo = "extremo_der"
            sub_x = xs_ord[m - 3:m]
            sub_y = ys_ord[m - 3:m]
        else:
            tipo = "centrada"
            sub_x = xs_ord[i - 1:i + 2]
            sub_y = ys_ord[i - 1:i + 2]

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
    f = lambda x: (x**2 * np.sin(x + 3)) / (1 + np.exp(3 * x))
    xs = [1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
    ys = [float(f(xi)) for xi in xs]
    df, detalles = derivada_3_puntos_tabla(xs, ys)
    print(df)
    print(f"\nP2(x) para x0=1.0: {detalles[0]['polinomio']}")

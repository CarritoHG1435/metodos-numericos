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


FORMULAS_5_PUNTOS = {
    "extremo_izq": {
        "nombre": "Extremo izquierdo (en x₀)",
        "formula_latex": r"f'(x_0) \approx \frac{1}{12h}\bigl[-25f_0 + 48f_1 - 36f_2 + 16f_3 - 3f_4\bigr]",
        "error_latex": r"E(x_0) = \frac{h^4}{5}\,f^{(5)}(\xi)",
        "desplazamientos": [0, 1, 2, 3, 4],
        "coeficientes": [-25.0, 48.0, -36.0, 16.0, -3.0],
        "indice_objetivo": 0,
    },
    "interior_izq": {
        "nombre": "Interior izquierdo (en x₁)",
        "formula_latex": r"f'(x_1) \approx \frac{1}{12h}\bigl[-3f_0 - 10f_1 + 18f_2 - 6f_3 + f_4\bigr]",
        "error_latex": r"E(x_1) = -\frac{h^4}{20}\,f^{(5)}(\xi)",
        "desplazamientos": [-1, 0, 1, 2, 3],
        "coeficientes": [-3.0, -10.0, 18.0, -6.0, 1.0],
        "indice_objetivo": 1,
    },
    "centrada": {
        "nombre": "Centrada (punto medio x₂)",
        "formula_latex": r"f'(x_2) \approx \frac{1}{12h}\bigl[f_0 - 8f_1 + 8f_3 - f_4\bigr]",
        "error_latex": r"E(x_2) = \frac{h^4}{30}\,f^{(5)}(\xi)",
        "desplazamientos": [-2, -1, 0, 1, 2],
        "coeficientes": [1.0, -8.0, 0.0, 8.0, -1.0],
        "indice_objetivo": 2,
    },
    "interior_der": {
        "nombre": "Interior derecho (en x₃)",
        "formula_latex": r"f'(x_3) \approx \frac{1}{12h}\bigl[-f_0 + 6f_1 - 18f_2 + 10f_3 + 3f_4\bigr]",
        "error_latex": r"E(x_3) = -\frac{h^4}{20}\,f^{(5)}(\xi)",
        "desplazamientos": [-3, -2, -1, 0, 1],
        "coeficientes": [-1.0, 6.0, -18.0, 10.0, 3.0],
        "indice_objetivo": 3,
    },
    "extremo_der": {
        "nombre": "Extremo derecho (en x₄)",
        "formula_latex": r"f'(x_4) \approx \frac{1}{12h}\bigl[3f_0 - 16f_1 + 36f_2 - 48f_3 + 25f_4\bigr]",
        "error_latex": r"E(x_4) = \frac{h^4}{5}\,f^{(5)}(\xi)",
        "desplazamientos": [-4, -3, -2, -1, 0],
        "coeficientes": [3.0, -16.0, 36.0, -48.0, 25.0],
        "indice_objetivo": 4,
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
    info = FORMULAS_5_PUNTOS[tipo]
    coefs = info["coeficientes"]
    aprox = sum(c * float(y) for c, y in zip(coefs, nodos_y)) / (12.0 * h)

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


def derivada_5_puntos(f, x0, h, tipo="centrada"):
    """
    Aproxima f'(x0) mediante la fórmula de 5 puntos
    (extremo_izq, interior_izq, centrada, interior_der o extremo_der),
    construyendo además el polinomio interpolante de Lagrange de grado 4 asociado.
    """
    h = float(h)
    x0 = float(x0)
    if h <= 0 or not np.isfinite(h):
        raise ValueError("El tamaño de paso h debe ser estrictamente positivo y finito.")
    if tipo not in FORMULAS_5_PUNTOS:
        raise ValueError(
            "Tipo inválido. Usa 'extremo_izq', 'interior_izq', 'centrada', 'interior_der' o 'extremo_der'."
        )

    desp = FORMULAS_5_PUNTOS[tipo]["desplazamientos"]
    nodos_x = [x0 + k * h for k in desp]
    nodos_y = [float(f(xi)) for xi in nodos_x]
    if not all(np.isfinite(nodos_y)):
        raise ValueError("La función produjo valores no finitos en alguno de los nodos.")

    return _construir_resultado(nodos_x, nodos_y, h, tipo)


def derivada_5_puntos_tabla(xs, ys):
    """
    Calcula f'(x_i) para todos los nodos de una tabla igualmente espaciada
    aplicando en cada punto la fórmula de 5 puntos de mayor precisión disponible
    (centrada en nodos interiores, interiores en índices 1 y m-2, extremos en fronteras).
    """
    if len(xs) != len(ys):
        raise ValueError("Las listas de x y f(x) deben tener la misma longitud.")
    if len(xs) < 5:
        raise ValueError("Se requieren al menos 5 puntos para aplicar la fórmula de 5 puntos.")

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
            sub_x = xs_ord[0:5]
            sub_y = ys_ord[0:5]
        elif i == 1:
            tipo = "interior_izq"
            sub_x = xs_ord[0:5]
            sub_y = ys_ord[0:5]
        elif i == m - 2:
            tipo = "interior_der"
            sub_x = xs_ord[m - 5:m]
            sub_y = ys_ord[m - 5:m]
        elif i == m - 1:
            tipo = "extremo_der"
            sub_x = xs_ord[m - 5:m]
            sub_y = ys_ord[m - 5:m]
        else:
            tipo = "centrada"
            sub_x = xs_ord[i - 2:i + 3]
            sub_y = ys_ord[i - 2:i + 3]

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
    res = derivada_5_puntos(f, x0=0.5, h=0.2, tipo="centrada")
    print(f"Fórmula: {res['nombre_formula']}")
    print(f"P4(x) = {res['polinomio']}")
    print(f"f'(0.5) aprox = {res['derivada']:.10f} (exacta = {np.cos(0.5):.10f})")

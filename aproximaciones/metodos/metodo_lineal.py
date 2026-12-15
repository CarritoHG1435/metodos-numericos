"""Aproximación lineal discreta por mínimos cuadrados: P_1(x) = a_0 + a_1 * x."""

import numpy as np
import pandas as pd

from aproximaciones.metodos.util_aprox import (
    metricas_ajuste,
    redondear_polinomio_sympy,
    validar_puntos_xy,
)


def aproximacion_lineal(xs, ys) -> dict:
    """
    Ajusta la recta P_1(x) = a_0 + a_1*x minimizando E = sum (y_i - (a_0 + a_1*x_i))^2
    mediante el sistema normal 2x2 y las fórmulas explícitas por determinantes (Cramer).
    """
    x_arr, y_arr = validar_puntos_xy(xs, ys, min_puntos=2)
    m = len(x_arr)

    sum_x = float(np.sum(x_arr))
    sum_y = float(np.sum(y_arr))
    sum_x2 = float(np.sum(x_arr ** 2))
    sum_xy = float(np.sum(x_arr * y_arr))

    det = m * sum_x2 - sum_x ** 2
    if abs(det) <= 1e-14:
        raise ValueError(
            "El determinante del sistema normal es nulo (todos los valores xᵢ son iguales)."
        )

    det_a0 = sum_x2 * sum_y - sum_x * sum_xy
    det_a1 = m * sum_xy - sum_x * sum_y
    a0 = det_a0 / det
    a1 = det_a1 / det

    f_modelo = lambda x: a0 + a1 * np.asarray(x, dtype=float)
    y_pred = f_modelo(x_arr)
    met = metricas_ajuste(y_arr, y_pred)

    matriz_A = np.array([[float(m), sum_x], [sum_x, sum_x2]], dtype=float)
    vector_b = np.array([sum_y, sum_xy], dtype=float)

    df_tabla = pd.DataFrame(
        {
            "i": list(range(1, m + 1)),
            "xᵢ": x_arr,
            "yᵢ": y_arr,
            "xᵢ²": x_arr ** 2,
            "xᵢ·yᵢ": x_arr * y_arr,
            "P₁(xᵢ)": y_pred,
            "Residuo (yᵢ − P₁)": met["residuos"],
            "(yᵢ − P₁)²": met["residuos"] ** 2,
        }
    )

    return {
        "m": m,
        "a0": float(a0),
        "a1": float(a1),
        "coeficientes": np.array([a0, a1], dtype=float),
        "sum_x": sum_x,
        "sum_y": sum_y,
        "sum_x2": sum_x2,
        "sum_xy": sum_xy,
        "det": float(det),
        "det_a0": float(det_a0),
        "det_a1": float(det_a1),
        "matriz_A": matriz_A,
        "vector_b": vector_b,
        "f_modelo": f_modelo,
        "pol_sympy": redondear_polinomio_sympy([a0, a1]),
        "y_pred": y_pred,
        "E": met["E"],
        "rmse": met["rmse"],
        "r2": met["r2"],
        "df_tabla": df_tabla,
    }


if __name__ == "__main__":
    res = aproximacion_lineal([1, 2, 3, 4, 5], [1.3, 3.5, 4.2, 5.0, 7.0])
    print(f"P1(x) = {res['a0']:.6f} + {res['a1']:.6f}x | E = {res['E']:.6f} | R^2 = {res['r2']:.6f}")

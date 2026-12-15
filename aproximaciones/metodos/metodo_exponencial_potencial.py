"""Aproximación exponencial (y = b*e^(a*x)) y potencial (y = b*x^a) por linealización."""

import numpy as np
import pandas as pd

from aproximaciones.metodos.metodo_lineal import aproximacion_lineal
from aproximaciones.metodos.util_aprox import metricas_ajuste, validar_puntos_xy


def aproximacion_exponencial(xs, ys) -> dict:
    """
    Ajusta y = b * exp(a * x) linealizando mediante ln(y) = ln(b) + a * x:
        z_i = ln(y_i),   c = ln(b)  =>  b = exp(c)
    Requiere y_i > 0 para todos los datos.
    """
    x_arr, y_arr = validar_puntos_xy(xs, ys, min_puntos=2)
    if np.any(y_arr <= 0.0):
        raise ValueError("La aproximación exponencial requiere estrictamente yᵢ > 0 para poder aplicar ln(yᵢ).")

    z_arr = np.log(y_arr)
    res_lin = aproximacion_lineal(x_arr, z_arr)

    c = res_lin["a0"]
    a = res_lin["a1"]
    b = float(np.exp(c))

    f_modelo = lambda x: b * np.exp(a * np.asarray(x, dtype=float))
    y_pred = np.asarray(f_modelo(x_arr), dtype=float)
    met_orig = metricas_ajuste(y_arr, y_pred)

    df_tabla = pd.DataFrame(
        {
            "i": list(range(1, len(x_arr) + 1)),
            "xᵢ": x_arr,
            "yᵢ": y_arr,
            "zᵢ = ln(yᵢ)": z_arr,
            "ẑᵢ = c + a·xᵢ": res_lin["y_pred"],
            "ŷᵢ = b·e^(a·xᵢ)": y_pred,
            "Residuo (yᵢ − ŷᵢ)": met_orig["residuos"],
            "(yᵢ − ŷᵢ)²": met_orig["residuos"] ** 2,
        }
    )

    return {
        "tipo": "exponencial",
        "m": len(x_arr),
        "a": float(a),
        "b": float(b),
        "c": float(c),
        "x_lin": x_arr,
        "z_lin": z_arr,
        "f_lineal": res_lin["f_modelo"],
        "f_modelo": f_modelo,
        "y_pred": y_pred,
        "E": met_orig["E"],
        "rmse": met_orig["rmse"],
        "r2": met_orig["r2"],
        "E_lineal": res_lin["E"],
        "r2_lineal": res_lin["r2"],
        "res_lineal": res_lin,
        "df_tabla": df_tabla,
    }


def aproximacion_potencial(xs, ys) -> dict:
    """
    Ajusta y = b * x^a linealizando mediante ln(y) = ln(b) + a * ln(x):
        u_i = ln(x_i),   z_i = ln(y_i),   c = ln(b)  =>  b = exp(c)
    Requiere x_i > 0 e y_i > 0 para todos los datos.
    """
    x_arr, y_arr = validar_puntos_xy(xs, ys, min_puntos=2)
    if np.any(x_arr <= 0.0) or np.any(y_arr <= 0.0):
        raise ValueError("La aproximación potencial requiere estrictamente xᵢ > 0 e yᵢ > 0 para aplicar ln.")

    u_arr = np.log(x_arr)
    z_arr = np.log(y_arr)
    res_lin = aproximacion_lineal(u_arr, z_arr)

    c = res_lin["a0"]
    a = res_lin["a1"]
    b = float(np.exp(c))

    f_modelo = lambda x: b * (np.asarray(x, dtype=float) ** a)
    y_pred = np.asarray(f_modelo(x_arr), dtype=float)
    met_orig = metricas_ajuste(y_arr, y_pred)

    df_tabla = pd.DataFrame(
        {
            "i": list(range(1, len(x_arr) + 1)),
            "xᵢ": x_arr,
            "yᵢ": y_arr,
            "uᵢ = ln(xᵢ)": u_arr,
            "zᵢ = ln(yᵢ)": z_arr,
            "ẑᵢ = c + a·uᵢ": res_lin["y_pred"],
            "ŷᵢ = b·xᵢ^a": y_pred,
            "Residuo (yᵢ − ŷᵢ)": met_orig["residuos"],
            "(yᵢ − ŷᵢ)²": met_orig["residuos"] ** 2,
        }
    )

    return {
        "tipo": "potencial",
        "m": len(x_arr),
        "a": float(a),
        "b": float(b),
        "c": float(c),
        "x_lin": u_arr,
        "z_lin": z_arr,
        "f_lineal": res_lin["f_modelo"],
        "f_modelo": f_modelo,
        "y_pred": y_pred,
        "E": met_orig["E"],
        "rmse": met_orig["rmse"],
        "r2": met_orig["r2"],
        "E_lineal": res_lin["E"],
        "r2_lineal": res_lin["r2"],
        "res_lineal": res_lin,
        "df_tabla": df_tabla,
    }


if __name__ == "__main__":
    rexp = aproximacion_exponencial([1, 2, 3, 4], [2.5, 4.1, 6.7, 11.1])
    print(f"Exp: y = {rexp['b']:.6f} * exp({rexp['a']:.6f} * x), E = {rexp['E']:.6f}")
    rpot = aproximacion_potencial([1, 2, 3, 4], [2.1, 7.9, 18.2, 31.8])
    print(f"Pot: y = {rpot['b']:.6f} * x^{rpot['a']:.6f}, E = {rpot['E']:.6f}")

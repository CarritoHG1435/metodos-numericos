"""Aproximación por mínimos cuadrados mediante combinación lineal de funciones l.i.: Z^T Z A = Z^T Y."""

import numpy as np
import pandas as pd
import sympy as sp

from aproximaciones.metodos.util_aprox import (
    metricas_ajuste,
    parsear_funcion_x,
    validar_puntos_xy,
)


def aproximacion_combinacion_lineal(xs, ys, funciones_base_str: list) -> dict:
    """
    Ajusta g(x) = sum_{j=0}^n a_j * z_j(x) sobre m puntos (x_i, y_i) resolviendo
    las ecuaciones normales matriciales:
        Z^T Z A = Z^T Y
    donde Z_{i, j} = z_j(x_i) ∈ R^{m x (n+1)}.
    """
    if not funciones_base_str:
        raise ValueError("Debes proporcionar al menos una función base z_j(x).")

    limpias = [s.strip() for s in funciones_base_str if s and s.strip()]
    if not limpias:
        raise ValueError("Debes proporcionar al menos una función base válida z_j(x).")

    num_funcs = len(limpias)
    x_arr, y_arr = validar_puntos_xy(xs, ys, min_puntos=num_funcs)
    m = len(x_arr)

    funcs_num = []
    exprs_base = []
    for idx, texto in enumerate(limpias):
        try:
            fn, expr = parsear_funcion_x(texto)
        except Exception as exc:
            raise ValueError(f"Error en la función base z_{idx}(x) = '{texto}': {exc}") from exc
        funcs_num.append(fn)
        exprs_base.append(expr)

    # Construir matriz de diseño Z de tamaño m x (n + 1), donde Z[i, j] = z_j(x_i)
    Z = np.empty((m, num_funcs), dtype=float)
    for j, fn in enumerate(funcs_num):
        try:
            col = np.asarray(fn(x_arr), dtype=float)
            if col.ndim == 0:
                col = np.full(m, float(col), dtype=float)
        except Exception as exc:
            raise ValueError(f"No se pudo evaluar z_{j}(x) = '{limpias[j]}' en los datos: {exc}") from exc
        if not np.all(np.isfinite(col)):
            raise ValueError(
                f"La función base z_{j}(x) = '{limpias[j]}' produjo valores no finitos en los datos."
            )
        Z[:, j] = col

    ZTZ = Z.T @ Z
    ZTY = Z.T @ y_arr
    rango = int(np.linalg.matrix_rank(Z))
    if rango < num_funcs:
        raise ValueError(
            f"Las funciones base son linealmente dependientes sobre los nodos dados "
            f"(rango(Z) = {rango} < {num_funcs}). Revisa las funciones base o agrega datos distintos."
        )

    cond = float(np.linalg.cond(ZTZ))
    try:
        coef = np.linalg.solve(ZTZ, ZTY)
    except np.linalg.LinAlgError as exc:
        raise ValueError("La matriz normal Z^T Z es singular y no puede invertirse.") from exc

    def f_modelo(x):
        x_v = np.asarray(x, dtype=float)
        es_escalar = x_v.ndim == 0
        x_flat = np.atleast_1d(x_v)
        total = np.zeros_like(x_flat, dtype=float)
        for cj, fn in zip(coef, funcs_num):
            val = np.asarray(fn(x_flat), dtype=float)
            if val.ndim == 0:
                val = np.full_like(x_flat, float(val), dtype=float)
            total += float(cj) * val
        return float(total[0]) if es_escalar else total

    y_pred = np.asarray(f_modelo(x_arr), dtype=float)
    met = metricas_ajuste(y_arr, y_pred)

    # Expresión simbólica redondeada g(x) = sum a_j z_j(x)
    g_expr = sp.Integer(0)
    for cj, ex in zip(coef, exprs_base):
        c_red = round(float(cj), 6)
        if c_red != 0.0 or num_funcs == 1:
            g_expr += sp.Float(c_red) * ex

    cols_z = [f"z_{j}(x)" for j in range(num_funcs)]
    df_Z = pd.DataFrame(Z, index=[f"i={i + 1} (x={x_arr[i]:g})" for i in range(m)], columns=cols_z)
    df_normal = pd.DataFrame(ZTZ, index=[f"k={k} ({cols_z[k]})" for k in range(num_funcs)], columns=[f"a_{j}" for j in range(num_funcs)])
    df_normal["ZᵀY"] = ZTY

    df_tabla = pd.DataFrame(
        {
            "i": list(range(1, m + 1)),
            "xᵢ": x_arr,
            "yᵢ": y_arr,
            "g(xᵢ)": y_pred,
            "Residuo (yᵢ − g)": met["residuos"],
            "(yᵢ − g)²": met["residuos"] ** 2,
        }
    )

    return {
        "m": m,
        "num_funciones": num_funcs,
        "funciones_str": limpias,
        "exprs_base": exprs_base,
        "coeficientes": coef,
        "Z": Z,
        "ZTZ": ZTZ,
        "ZTY": ZTY,
        "rango": rango,
        "condicion": cond,
        "f_modelo": f_modelo,
        "g_sympy": g_expr,
        "y_pred": y_pred,
        "E": met["E"],
        "rmse": met["rmse"],
        "r2": met["r2"],
        "df_Z": df_Z,
        "df_normal": df_normal,
        "df_tabla": df_tabla,
    }


if __name__ == "__main__":
    xs = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
    ys = [1.1, 2.8, 2.7, 1.2, -0.3, -0.8]
    res = aproximacion_combinacion_lineal(xs, ys, ["1", "sin(x)", "cos(x)"])
    print("Coef:", res["coeficientes"], "E:", res["E"], "R^2:", res["r2"])

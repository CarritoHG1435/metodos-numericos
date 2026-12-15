"""Aproximación polinomial discreta por mínimos cuadrados: P_n(x) = sum_{j=0}^n a_j x^j."""

import numpy as np
import pandas as pd

from aproximaciones.metodos.util_aprox import (
    metricas_ajuste,
    redondear_polinomio_sympy,
    validar_puntos_xy,
)


def aproximacion_polinomial(xs, ys, grado: int = 2) -> dict:
    """
    Ajusta un polinomio P_n(x) = a_0 + a_1*x + ... + a_n*x^n de grado n a m puntos (x_i, y_i)
    resolviendo el sistema normal:
        sum_{j=0}^n (sum_{i=1}^m x_i^{j+k}) a_j = sum_{i=1}^m x_i^k y_i   (k = 0..n)
    """
    if not isinstance(grado, (int, np.integer)) or int(grado) < 1:
        raise ValueError("El grado del polinomio debe ser un entero mayor o igual a 1.")
    grado = int(grado)

    x_arr, y_arr = validar_puntos_xy(xs, ys, min_puntos=grado + 1)
    n_distintos = len(np.unique(x_arr))
    if n_distintos < grado + 1:
        raise ValueError(
            f"Para un polinomio de grado {grado} se requieren al menos {grado + 1} valores distintos de x "
            f"(se encontraron {n_distintos})."
        )

    m = len(x_arr)
    dim = grado + 1
    potencias_sum = [float(np.sum(x_arr ** p)) for p in range(2 * grado + 1)]

    matriz_A = np.empty((dim, dim), dtype=float)
    for k in range(dim):
        for j in range(dim):
            matriz_A[k, j] = potencias_sum[k + j]

    vector_b = np.array([float(np.sum((x_arr ** k) * y_arr)) for k in range(dim)], dtype=float)

    try:
        coef = np.linalg.solve(matriz_A, vector_b)
    except np.linalg.LinAlgError as exc:
        raise ValueError("El sistema normal es singular y no puede resolverse de forma única.") from exc

    cond = float(np.linalg.cond(matriz_A))

    def f_modelo(x):
        x_v = np.asarray(x, dtype=float)
        # Evaluación estable tipo Horner usando coeficientes ordenados de mayor a menor grado
        return np.polyval(coef[::-1], x_v)

    y_pred = np.asarray(f_modelo(x_arr), dtype=float)
    met = metricas_ajuste(y_arr, y_pred)

    df_tabla = pd.DataFrame(
        {
            "i": list(range(1, m + 1)),
            "xᵢ": x_arr,
            "yᵢ": y_arr,
            f"P_{grado}(xᵢ)": y_pred,
            "Residuo (yᵢ − Pₙ)": met["residuos"],
            "(yᵢ − Pₙ)²": met["residuos"] ** 2,
        }
    )

    etiquetas_col = [f"a_{j}" for j in range(dim)]
    etiquetas_fil = [f"Ec. {k} (x^{k})" for k in range(dim)]
    df_sistema = pd.DataFrame(matriz_A, index=etiquetas_fil, columns=etiquetas_col)
    df_sistema["RHS (∑xᵢᵏ yᵢ)"] = vector_b

    return {
        "m": m,
        "grado": grado,
        "coeficientes": coef,
        "matriz_A": matriz_A,
        "vector_b": vector_b,
        "condicion": cond,
        "f_modelo": f_modelo,
        "pol_sympy": redondear_polinomio_sympy(coef),
        "y_pred": y_pred,
        "E": met["E"],
        "rmse": met["rmse"],
        "r2": met["r2"],
        "df_tabla": df_tabla,
        "df_sistema": df_sistema,
    }


if __name__ == "__main__":
    res = aproximacion_polinomial([0, 0.25, 0.5, 0.75, 1.0], [1.0, 1.284, 1.6487, 2.117, 2.7183], grado=2)
    print("Coeficientes:", res["coeficientes"], "E:", res["E"])

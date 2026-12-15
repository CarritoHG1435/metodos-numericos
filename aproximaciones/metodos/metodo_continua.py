"""Aproximación polinomial continua de funciones f ∈ C[a, b] por mínimos cuadrados."""

import numpy as np
import pandas as pd

from aproximaciones.metodos.util_aprox import (
    integral_numerica,
    redondear_polinomio_sympy,
)


def aproximacion_continua(f, a: float, b: float, grado: int = 3) -> dict:
    """
    Encuentra el polinomio P_n(x) = sum_{i=0}^n a_i x^i que minimiza
        E(a_0, ..., a_n) = int_a^b [f(x) - P_n(x)]^2 dx
    resolviendo el sistema normal:
        sum_{i=0}^n a_i * int_a^b x^{i+j} dx = int_a^b f(x) * x^j dx   (j = 0..n)
    """
    a, b = float(a), float(b)
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError("Los extremos del intervalo [a, b] deben ser finitos.")
    if a >= b:
        raise ValueError("El límite inferior a debe ser estrictamente menor que el límite superior b.")
    if not isinstance(grado, (int, np.integer)) or int(grado) < 0:
        raise ValueError("El grado del polinomio debe ser un entero mayor o igual a 0.")

    grado = int(grado)
    dim = grado + 1

    # Matriz exacta de momentos: int_a^b x^{i+j} dx = (b^{i+j+1} - a^{i+j+1}) / (i + j + 1)
    matriz_A = np.empty((dim, dim), dtype=float)
    for j in range(dim):
        for i in range(dim):
            k = i + j
            matriz_A[j, i] = (b ** (k + 1) - a ** (k + 1)) / (k + 1)

    # Vector del lado derecho: int_a^b f(x) * x^j dx
    vector_b = np.empty(dim, dtype=float)
    for j in range(dim):
        vector_b[j] = integral_numerica(
            lambda x, deg=j: f(x) * (np.asarray(x, dtype=float) ** deg), a, b
        )

    cond = float(np.linalg.cond(matriz_A))
    try:
        coef = np.linalg.solve(matriz_A, vector_b)
    except np.linalg.LinAlgError as exc:
        raise ValueError("El sistema normal continuo es numéricamente singular.") from exc

    def p_modelo(x):
        return np.polyval(coef[::-1], np.asarray(x, dtype=float))

    error_l2_cuad = integral_numerica(lambda x: (f(x) - p_modelo(x)) ** 2, a, b)
    error_l2_cuad = max(0.0, float(error_l2_cuad))
    error_l2 = float(np.sqrt(error_l2_cuad))

    x_muestra = np.linspace(a, b, 500)
    error_max = float(np.max(np.abs(np.asarray(f(x_muestra), dtype=float) - p_modelo(x_muestra))))

    etiquetas_col = [f"a_{i}" for i in range(dim)]
    etiquetas_fil = [f"j = {j}" for j in range(dim)]
    df_sistema = pd.DataFrame(matriz_A, index=etiquetas_fil, columns=etiquetas_col)
    df_sistema["∫ f(x)·xʲ dx"] = vector_b

    es_hilbert = (abs(a) < 1e-12) and (abs(b - 1.0) < 1e-12)

    return {
        "a": a,
        "b": b,
        "grado": grado,
        "coeficientes": coef,
        "matriz_A": matriz_A,
        "vector_b": vector_b,
        "condicion": cond,
        "es_hilbert": es_hilbert,
        "p_modelo": p_modelo,
        "pol_sympy": redondear_polinomio_sympy(coef),
        "E": error_l2_cuad,
        "error_l2": error_l2,
        "error_max": error_max,
        "df_sistema": df_sistema,
    }


if __name__ == "__main__":
    # Ejemplo de la pág. 5 del apunte: f(x) = sin(pi * x) en [0, 2], grado 3
    res = aproximacion_continua(lambda x: np.sin(np.pi * x), 0.0, 2.0, grado=3)
    print("Coeficientes:", np.round(res["coeficientes"], 6))
    print(f"E = {res['E']:.8f}, cond(A) = {res['condicion']:.2e}")

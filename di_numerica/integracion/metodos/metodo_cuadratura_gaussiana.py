"""Módulo de Integración Numérica por Cuadratura Gaussiana Simple (Gauss-Legendre, n = 2..5)."""

import math
import numpy as np
import pandas as pd

from di_numerica.integracion.metodos.metodo_trapecio import (
    evaluar_lagrange_num,
    integral_referencia,
)

# Nodos t_i ∈ (-1, 1) y pesos c_i obtenidos aparte a partir de los polinomios de Legendre P_n(t)
TABLA_GAUSS_LEGENDRE = {
    2: {
        "nodos": np.array([-math.sqrt(1.0 / 3.0), math.sqrt(1.0 / 3.0)], dtype=float),
        "pesos": np.array([1.0, 1.0], dtype=float),
        "nodos_txt": "±√(1/3) ≈ ±0.5773502692",
        "pesos_txt": "1, 1",
    },
    3: {
        "nodos": np.array([-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0)], dtype=float),
        "pesos": np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0], dtype=float),
        "nodos_txt": "0, ±√(3/5) ≈ ±0.7745966692",
        "pesos_txt": "8/9, 5/9",
    },
    4: {
        "nodos": np.array(
            [
                -math.sqrt((3.0 + 2.0 * math.sqrt(6.0 / 5.0)) / 7.0),
                -math.sqrt((3.0 - 2.0 * math.sqrt(6.0 / 5.0)) / 7.0),
                math.sqrt((3.0 - 2.0 * math.sqrt(6.0 / 5.0)) / 7.0),
                math.sqrt((3.0 + 2.0 * math.sqrt(6.0 / 5.0)) / 7.0),
            ],
            dtype=float,
        ),
        "pesos": np.array(
            [
                (18.0 - math.sqrt(30.0)) / 36.0,
                (18.0 + math.sqrt(30.0)) / 36.0,
                (18.0 + math.sqrt(30.0)) / 36.0,
                (18.0 - math.sqrt(30.0)) / 36.0,
            ],
            dtype=float,
        ),
        "nodos_txt": "±0.3399810436, ±0.8611363116",
        "pesos_txt": "0.6521451549, 0.3478548451",
    },
    5: {
        "nodos": np.array(
            [
                -(1.0 / 3.0) * math.sqrt(5.0 + 2.0 * math.sqrt(10.0 / 7.0)),
                -(1.0 / 3.0) * math.sqrt(5.0 - 2.0 * math.sqrt(10.0 / 7.0)),
                0.0,
                (1.0 / 3.0) * math.sqrt(5.0 - 2.0 * math.sqrt(10.0 / 7.0)),
                (1.0 / 3.0) * math.sqrt(5.0 + 2.0 * math.sqrt(10.0 / 7.0)),
            ],
            dtype=float,
        ),
        "pesos": np.array(
            [
                (322.0 - 13.0 * math.sqrt(70.0)) / 900.0,
                (322.0 + 13.0 * math.sqrt(70.0)) / 900.0,
                128.0 / 225.0,
                (322.0 + 13.0 * math.sqrt(70.0)) / 900.0,
                (322.0 - 13.0 * math.sqrt(70.0)) / 900.0,
            ],
            dtype=float,
        ),
        "nodos_txt": "0, ±0.5384693101, ±0.9061798459",
        "pesos_txt": "0.5688888889, 0.4786286705, 0.2369268851",
    },
}


def df_tabla_referencia_pesos() -> pd.DataFrame:
    """Devuelve la tabla de referencia de nodos t_i y pesos c_i hasta grado n = 5."""
    filas = []
    for n_val, info in TABLA_GAUSS_LEGENDRE.items():
        filas.append(
            {
                "Grado n": n_val,
                "Exactitud (2n − 1)": 2 * n_val - 1,
                "Nodos tᵢ ∈ [-1, 1]": info["nodos_txt"],
                "Pesos cᵢ": info["pesos_txt"],
            }
        )
    return pd.DataFrame(filas)


def cuadratura_gaussiana(f, a: float, b: float, n: int = 3) -> dict:
    """
    Aproxima la integral definida de f(x) en [a, b] mediante Cuadratura Gaussiana Simple
    (Gauss-Legendre) usando los nodos y pesos tabulados para n ∈ {2, 3, 4, 5}.
    """
    a, b = float(a), float(b)
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError("Los límites de integración [a, b] deben ser finitos.")
    if a >= b:
        raise ValueError("El límite inferior a debe ser estrictamente menor que el límite superior b.")
    if not isinstance(n, (int, np.integer)) or int(n) not in TABLA_GAUSS_LEGENDRE:
        raise ValueError("El grado n debe pertenecer a la tabla disponible: {2, 3, 4, 5}.")

    n = int(n)
    nodos_t = TABLA_GAUSS_LEGENDRE[n]["nodos"].copy()
    pesos_c = TABLA_GAUSS_LEGENDRE[n]["pesos"].copy()

    mitad = 0.5 * (a + b)
    semiancho = 0.5 * (b - a)
    nodos_x = mitad + semiancho * nodos_t

    nodos_y = []
    for x_val in nodos_x:
        try:
            y_val = float(f(float(x_val)))
        except Exception as exc:
            raise ValueError(f"No se pudo evaluar f(x) en x = {x_val:.6g}: {exc}") from exc
        if not np.isfinite(y_val):
            raise ValueError(f"La función f(x) produjo un valor no finito en x = {x_val:.6g}.")
        nodos_y.append(y_val)

    nodos_y_arr = np.asarray(nodos_y, dtype=float)
    productos = pesos_c * nodos_y_arr
    aportes = semiancho * productos
    integral = float(np.sum(aportes))

    df_evaluacion = pd.DataFrame(
        {
            "i": list(range(1, n + 1)),
            "tᵢ ∈ [-1, 1]": nodos_t,
            "Peso cᵢ": pesos_c,
            "xᵢ ∈ [a, b]": nodos_x,
            "f(xᵢ)": nodos_y_arr,
            "cᵢ · f(xᵢ)": productos,
            "Aporte ((b−a)/2)·cᵢ·f(xᵢ)": aportes,
        }
    )

    return {
        "integral": integral,
        "a": a,
        "b": b,
        "n": n,
        "grado_exactitud": 2 * n - 1,
        "nodos_t": nodos_t,
        "pesos_c": pesos_c,
        "nodos_x": nodos_x,
        "nodos_y": nodos_y_arr,
        "aportes": aportes,
        "df_evaluacion": df_evaluacion,
    }


__all__ = [
    "TABLA_GAUSS_LEGENDRE",
    "df_tabla_referencia_pesos",
    "cuadratura_gaussiana",
    "evaluar_lagrange_num",
    "integral_referencia",
]


if __name__ == "__main__":
    res_ej = cuadratura_gaussiana(lambda x: x ** 2 * np.sin(3 * x - 2), 2.0, 5.0, n=3)
    print(f"Integral (n=3) = {res_ej['integral']:.6f}")

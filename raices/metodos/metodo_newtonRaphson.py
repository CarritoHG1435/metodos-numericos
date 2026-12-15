import numpy as np
import pandas as pd


def newton_raphson(f, dfx, x0, err, max_iter=100):
    """Método de Newton-Raphson para f(x) = 0 a partir de x0."""
    x0 = float(x0)
    err = float(err)
    max_iter = int(max_iter)

    df0 = float(dfx(x0))
    if abs(df0) <= 1e-15:
        raise ValueError(
            f"La derivada f'(x₀) es nula en x₀ = {x0:g}; elige otro punto inicial donde f'(x₀) ≠ 0."
        )

    p1_0 = x0 - float(f(x0)) / df0
    err_0 = abs((p1_0 - x0) / p1_0) if abs(p1_0) > 1e-15 else abs(p1_0 - x0)

    vec_p0 = [x0]
    vec_p1 = [p1_0]
    vec_err = [err_0]

    i = 1
    while vec_err[-1] > err and i < max_iter:
        xi = vec_p1[-1]
        dfxi = float(dfx(xi))
        if not np.isfinite(dfxi) or abs(dfxi) <= 1e-15:
            raise ValueError(
                f"La derivada se anuló o divergió en la iteración {i} (x = {xi:g})."
            )
        fxi = float(f(xi))
        if not np.isfinite(fxi):
            raise ValueError(f"f(x) produjo un valor no finito en la iteración {i}.")

        x_next = xi - fxi / dfxi
        if not np.isfinite(x_next):
            raise ValueError(f"El método divergió en la iteración {i}.")

        err_i = abs((x_next - xi) / x_next) if abs(x_next) > 1e-15 else abs(x_next - xi)
        vec_p0.append(xi)
        vec_p1.append(x_next)
        vec_err.append(err_i)
        i += 1

    df = pd.DataFrame({"p0": vec_p0, "p1": vec_p1, "err": vec_err})
    resul = float(df["p1"].iloc[-1])
    return df, resul

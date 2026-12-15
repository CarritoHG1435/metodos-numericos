import numpy as np
import pandas as pd


def sec(p0, p1, f):
    """Intersección de la recta secante por (p0, f(p0)) y (p1, f(p1)) con el eje x."""
    fp0, fp1 = float(f(p0)), float(f(p1))
    denom = fp1 - fp0
    if not np.isfinite(denom) or abs(denom) <= 1e-15:
        raise ValueError(
            f"División entre cero en la secante: f({p1:g}) ≈ f({p0:g}). Elige otros puntos iniciales."
        )
    return float(p1) - fp1 * (float(p1) - float(p0)) / denom


def secante(f, a, b, err, max_iter=100):
    """Método de la Secante para f(x) = 0 a partir de p0 = a y p1 = b."""
    a, b, err, max_iter = float(a), float(b), float(err), int(max_iter)
    if abs(b - a) <= 1e-15:
        raise ValueError("Los puntos iniciales p₀ y p₁ deben ser distintos.")

    p0 = [a]
    p1 = [b]
    p2_0 = sec(a, b, f)
    p2 = [p2_0]
    errs = [abs(p2_0 - b)]

    i = 1
    while errs[-1] > err and i < max_iter:
        if abs(float(f(p2[-1]))) <= 1e-15:
            break
        p0_next = p1[-1]
        p1_next = p2[-1]
        p2_next = sec(p0_next, p1_next, f)
        if not np.isfinite(p2_next):
            raise ValueError(f"El método divergió en la iteración {i}.")
        p0.append(p0_next)
        p1.append(p1_next)
        p2.append(p2_next)
        errs.append(abs(p2_next - p1_next))
        i += 1

    df = pd.DataFrame({"p0": p0, "p1": p1, "p2": p2, "err": errs})
    return df, float(df["p2"].iloc[-1])

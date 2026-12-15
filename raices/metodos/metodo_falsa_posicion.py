import numpy as np
import pandas as pd


def sec(p0, p1, f):
    """Intersección de la recta secante entre (p0, f(p0)) y (p1, f(p1)) con el eje x."""
    fp0, fp1 = float(f(p0)), float(f(p1))
    denom = fp1 - fp0
    if not np.isfinite(denom) or abs(denom) <= 1e-15:
        raise ValueError("División entre cero al calcular la secante (f(a) ≈ f(b)).")
    return float(p1) - fp1 * (float(p1) - float(p0)) / denom


def falsa_posicion(a, b, f, err, max_iter=100):
    """Método de Falsa Posición (Regula Falsi) en [a, b] con f(a)·f(b) < 0."""
    a, b, err, max_iter = float(a), float(b), float(err), int(max_iter)
    if a >= b:
        raise ValueError("El límite inferior a debe ser menor que el límite superior b.")

    fa, fb = float(f(a)), float(f(b))
    if not (np.isfinite(fa) and np.isfinite(fb)):
        raise ValueError("f(a) y f(b) deben ser valores finitos.")
    if fa * fb > 0:
        raise ValueError("Debe haber cambio de signo entre f(a) y f(b) (f(a)·f(b) < 0).")
    if abs(fa) <= 1e-15:
        return pd.DataFrame({"a": [a], "b": [b], "c": [a], "err": [0.0]}), a
    if abs(fb) <= 1e-15:
        return pd.DataFrame({"a": [a], "b": [b], "c": [b], "err": [0.0]}), b

    c0 = sec(a, b, f)
    err0 = abs((b - a) / b) if abs(b) > 1e-15 else abs(b - a)

    vec_a = [a]
    vec_b = [b]
    vec_c = [c0]
    vec_err = [err0]

    iteracion = 0
    while vec_err[-1] > err and iteracion < max_iter:
        fc = float(f(vec_c[-1]))
        if abs(fc) <= 1e-15:
            vec_err[-1] = 0.0
            break

        if float(f(vec_a[-1])) * fc < 0:
            a_next, b_next = vec_a[-1], vec_c[-1]
        elif float(f(vec_b[-1])) * fc < 0:
            a_next, b_next = vec_c[-1], vec_b[-1]
        else:
            raise ValueError("Se perdió el cambio de signo entre los extremos del intervalo.")

        nuevo_c = sec(a_next, b_next, f)
        if abs(nuevo_c) > 1e-15:
            err_next = abs((nuevo_c - vec_c[-1]) / nuevo_c)
        else:
            err_next = abs(nuevo_c - vec_c[-1])

        vec_a.append(a_next)
        vec_b.append(b_next)
        vec_c.append(nuevo_c)
        vec_err.append(err_next)
        iteracion += 1

    df = pd.DataFrame(
        {
            "a": np.array(vec_a),
            "b": np.array(vec_b),
            "c": np.array(vec_c),
            "err": np.array(vec_err),
        }
    )
    resul = float(df["c"].iloc[-1])
    return df, resul

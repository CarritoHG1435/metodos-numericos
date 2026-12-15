"""Aceleración de la convergencia Δ² de Aitken y Método de Steffensen."""

import numpy as np
import pandas as pd


def _evaluar_real(fn, x_val: float, nombre: str = "función") -> float:
    """Evalúa una función escalar validando que el resultado sea real y finito."""
    val = fn(x_val)
    if isinstance(val, (complex, np.complexfloating)):
        if abs(val.imag) > 1e-12:
            raise ValueError(
                f"La {nombre} produjo un número complejo en x = {x_val:g} ({val}). Revisa el dominio."
            )
        val = val.real
    res = float(val)
    if not np.isfinite(res):
        raise ValueError(f"La {nombre} produjo un valor no finito en x = {x_val:g}.")
    return res


def aitken_delta2(p0: float, p1: float, p2: float) -> tuple[float, float, float]:
    """
    Calcula Δp0 = p1 - p0, Δ²p0 = p2 - 2*p1 + p0 y la aproximación acelerada de Aitken:
        p_hat = p0 - (Δp0)^2 / Δ²p0
    Si Δ²p0 ≈ 0, devuelve p2 como mejor aproximación disponible.
    """
    d1 = float(p1 - p0)
    d2 = float(p2 - 2.0 * p1 + p0)
    if abs(d2) <= 1e-15:
        return d1, d2, float(p2)
    p_hat = float(p0 - (d1 ** 2) / d2)
    return d1, d2, p_hat


def steffensen(g, p0: float, err: float = 1e-6, max_iter: int = 100) -> dict:
    """
    Método de Steffensen (aceleración Δ² de Aitken aplicada iterativamente a punto fijo x = g(x)).
    También genera la sucesión de punto fijo clásico para comparación directa de convergencia.
    """
    p_curr = float(p0)
    err = float(err)
    max_iter = int(max_iter)

    filas = []
    convergio = False

    for k in range(max_iter):
        p1 = _evaluar_real(g, p_curr, "g(x)")
        p2 = _evaluar_real(g, p1, "g(x)")
        d1, d2, p_hat = aitken_delta2(p_curr, p1, p2)

        if not np.isfinite(p_hat):
            raise ValueError(f"El método de Steffensen divergió en la iteración {k}.")

        err_abs = abs(p_hat - p_curr)
        filas.append(
            {
                "k": k,
                "p₀⁽ᵏ⁾": p_curr,
                "p₁ = g(p₀)": p1,
                "p₂ = g(p₁)": p2,
                "Δp₀": d1,
                "Δ²p₀": d2,
                "p̂ₖ (Steffensen)": p_hat,
                "Error |p̂ₖ − p₀|": err_abs,
            }
        )

        if abs(d1) <= err or abs(d2) <= 1e-15 or err_abs <= err:
            p_curr = p_hat
            convergio = True
            break
        p_curr = p_hat

    df = pd.DataFrame(filas)

    # Sucesión de punto fijo clásico desde el mismo p0 (hasta máx. 60 pasos o convergencia)
    pf_seq = [float(p0)]
    pf_convergio = False
    try:
        for _ in range(min(max_iter, 60)):
            nxt = _evaluar_real(g, pf_seq[-1], "g(x)")
            pf_seq.append(nxt)
            if abs(nxt - pf_seq[-2]) <= err:
                pf_convergio = True
                break
    except ValueError:
        pass

    return {
        "raiz": float(p_curr),
        "iteraciones": len(df),
        "convergio": convergio,
        "df": df,
        "pf_seq": np.array(pf_seq, dtype=float),
        "pf_convergio": pf_convergio,
    }


def aitken_sobre_secante(f, p0: float, p1: float, err: float = 1e-6, max_iter: int = 100) -> dict:
    """
    Aplica la aceleración Δ² de Aitken a la sucesión generada por el método de la Secante
    para f(x) = 0 con puntos iniciales p0 y p1 (como en el ejercicio de la pág. 2 del apunte).
    """
    p0, p1, err, max_iter = float(p0), float(p1), float(err), int(max_iter)
    if abs(p1 - p0) <= 1e-15:
        raise ValueError("Los puntos iniciales p₀ y p₁ deben ser distintos.")

    def paso_secante(a_val: float, b_val: float) -> float:
        fa = _evaluar_real(f, a_val, "f(x)")
        fb = _evaluar_real(f, b_val, "f(x)")
        denom = fb - fa
        if abs(denom) <= 1e-15:
            return b_val
        return float(b_val - fb * (b_val - a_val) / denom)

    # 1. Sucesión completa de Secante estándar
    sec_seq = [p0, p1]
    for _ in range(max_iter):
        nxt = paso_secante(sec_seq[-2], sec_seq[-1])
        sec_seq.append(nxt)
        if abs(nxt - sec_seq[-2]) <= err or abs(_evaluar_real(f, nxt, "f(x)")) <= 1e-14:
            break

    # 2. Sucesión acelerada con Δ² de Aitken sobre cada terna consecutiva (p_n, p_{n+1}, p_{n+2})
    filas_aitken = []
    for n in range(len(sec_seq) - 2):
        a0, a1, a2 = sec_seq[n], sec_seq[n + 1], sec_seq[n + 2]
        d1, d2, ph = aitken_delta2(a0, a1, a2)
        f_ph = _evaluar_real(f, ph, "f(x)")
        filas_aitken.append(
            {
                "n": n,
                "pₙ": a0,
                "pₙ₊₁": a1,
                "pₙ₊₂": a2,
                "Δpₙ": d1,
                "Δ²pₙ": d2,
                "p̂ₙ (Aitken)": ph,
                "|f(p̂ₙ)|": abs(f_ph),
            }
        )

    df_aitken = pd.DataFrame(filas_aitken)
    raiz = float(df_aitken["p̂ₙ (Aitken)"].iloc[-1]) if not df_aitken.empty else float(sec_seq[-1])

    return {
        "raiz": raiz,
        "sec_seq": np.array(sec_seq, dtype=float),
        "df_aitken": df_aitken,
        "iter_secante": len(sec_seq) - 2,
    }

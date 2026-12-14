"""Módulo de resolución numérica para el Método de Runge-Kutta de Orden 2 (RK2 — Punto Medio)."""

import numpy as np

from edos.metodos.util_edos import construir_malla_t, evaluar_f_seguro


def resolver_rk2(f, a: float, b: float, y0: float, h: float = None, n: int = None) -> dict:
    """
    Aproxima la solución del PVI y' = f(t, y), y(a) = y0 en [a, b] mediante RK2 (Punto Medio):
        k_1 = f(t_i, w_i)
        k_2 = f(t_i + h/2, w_i + (h/2) * k_1)
        w_{i+1} = w_i + h * k_2

    Retorna:
        dict con llaves: "t", "w", "h", "n", "tabla".
    """
    y0 = float(y0)
    if not np.isfinite(y0):
        raise ValueError("La condición inicial y(a) debe ser un número finito.")

    t_vals, h_base, n_pasos = construir_malla_t(a, b, h=h, n=n)
    w_vals = np.empty(n_pasos + 1, dtype=float)
    w_vals[0] = y0

    tabla = []
    for i in range(n_pasos):
        ti = float(t_vals[i])
        wi = float(w_vals[i])
        hi = float(t_vals[i + 1] - t_vals[i])

        k1 = evaluar_f_seguro(f, ti, wi, etiqueta="k₁ = f(t, y)")
        k2 = evaluar_f_seguro(f, ti + 0.5 * hi, wi + 0.5 * hi * k1, etiqueta="k₂ = f(t+h/2, w+h/2·k₁)")

        w_sig = wi + hi * k2
        if not np.isfinite(w_sig) or abs(w_sig) > 1e15:
            raise ValueError(
                f"La aproximación divergió o produjo un valor no finito en el paso i = {i + 1} (t = {t_vals[i + 1]:.6g})."
            )

        w_vals[i + 1] = w_sig
        tabla.append(
            {
                "i": i,
                "t_i": ti,
                "w_i": wi,
                "k_1": k1,
                "k_2": k2,
                "w_{i+1}": w_sig,
            }
        )

    tabla.append(
        {
            "i": n_pasos,
            "t_i": float(t_vals[-1]),
            "w_i": float(w_vals[-1]),
            "k_1": np.nan,
            "k_2": np.nan,
            "w_{i+1}": np.nan,
        }
    )

    return {
        "t": t_vals,
        "w": w_vals,
        "h": h_base,
        "n": n_pasos,
        "tabla": tabla,
    }


if __name__ == "__main__":
    res = resolver_rk2(lambda t, y: y - t ** 2 + 1, 0.0, 2.0, 0.5, n=10)
    print(f"RK2 (h=0.2) w_10 = {res['w'][-1]:.6f}")

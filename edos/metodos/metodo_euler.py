"""Módulo de resolución numérica para el Método de Euler (Orden O(h))."""

import numpy as np

from edos.metodos.util_edos import construir_malla_t


def resolver_euler(f, a: float, b: float, y0: float, h: float = None, n: int = None) -> dict:
    """
    Aproxima la solución del PVI y' = f(t, y), y(a) = y0 en [a, b] mediante el Método de Euler:
        w_0 = y0
        w_{i+1} = w_i + h_i * f(t_i, w_i)

    Retorna:
        dict con llaves:
        - "t": np.ndarray de nodos t_0, ..., t_n
        - "w": np.ndarray de aproximaciones w_0, ..., w_n
        - "pendientes": np.ndarray de evaluaciones f(t_i, w_i)
        - "h": tamaño de paso base
        - "n": número total de pasos ejecutados
        - "tabla": lista de dicts con {"i", "t_i", "w_i", "f(t_i, w_i)", "h·f(t_i, w_i)", "w_{i+1}"}
    """
    y0 = float(y0)
    if not np.isfinite(y0):
        raise ValueError("La condición inicial y(a) debe ser un número finito.")

    t_vals, h_base, n_pasos = construir_malla_t(a, b, h=h, n=n)
    w_vals = np.empty(n_pasos + 1, dtype=float)
    f_vals = np.empty(n_pasos + 1, dtype=float)
    w_vals[0] = y0

    tabla = []
    for i in range(n_pasos):
        ti = float(t_vals[i])
        wi = float(w_vals[i])
        hi = float(t_vals[i + 1] - t_vals[i])

        try:
            fi = float(f(ti, wi))
        except Exception as exc:
            raise ValueError(
                f"No se pudo evaluar f(t, y) en t = {ti:.6g}, w = {wi:.6g}: {exc}"
            ) from exc
        if not np.isfinite(fi):
            raise ValueError(
                f"La función f(t, y) produjo un valor no finito en t = {ti:.6g}, w = {wi:.6g}."
            )

        inc = hi * fi
        w_sig = wi + inc
        if not np.isfinite(w_sig) or abs(w_sig) > 1e15:
            raise ValueError(
                f"La aproximación divergió o produjo un valor no finito en el paso i = {i + 1} (t = {t_vals[i + 1]:.6g})."
            )

        f_vals[i] = fi
        w_vals[i + 1] = w_sig
        tabla.append(
            {
                "i": i,
                "t_i": ti,
                "w_i": wi,
                "f(t_i, w_i)": fi,
                "h·f(t_i, w_i)": inc,
                "w_{i+1}": w_sig,
            }
        )

    # Evaluación final en t_n para completar la tabla
    tn = float(t_vals[-1])
    wn = float(w_vals[-1])
    try:
        fn = float(f(tn, wn))
        if not np.isfinite(fn):
            fn = np.nan
    except Exception:
        fn = np.nan
    f_vals[-1] = fn
    tabla.append(
        {
            "i": n_pasos,
            "t_i": tn,
            "w_i": wn,
            "f(t_i, w_i)": fn,
            "h·f(t_i, w_i)": np.nan,
            "w_{i+1}": np.nan,
        }
    )

    return {
        "t": t_vals,
        "w": w_vals,
        "pendientes": f_vals,
        "h": h_base,
        "n": n_pasos,
        "tabla": tabla,
    }


if __name__ == "__main__":
    # Ejemplo del apunte: y' = 3t^2, y(1) = 3 en [1, 3], n = 20
    res_apunte = resolver_euler(lambda t, y: 3 * t ** 2, 1.0, 3.0, 3.0, n=20)
    print(f"Ejemplo apunte w_20 = {res_apunte['w'][-1]:.6f} (exacta = 29.000000)")

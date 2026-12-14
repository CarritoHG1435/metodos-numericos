"""Módulo de resolución numérica para Métodos Multipaso Explícitos de Adams-Bashforth."""

import numpy as np

from edos.metodos.metodo_rk4 import resolver_rk4
from edos.metodos.util_edos import evaluar_f_seguro, validar_pvi


def _malla_uniforme_multipaso(a: float, b: float, min_pasos: int, h: float = None, n: int = None):
    """Construye una malla estrictamente uniforme para métodos multipaso."""
    if n is not None:
        a_v, b_v, h_v, n_v = validar_pvi(a, b, n=n)
    else:
        a_v, b_v, h_v, _ = validar_pvi(a, b, h=h)
        pasos_exactos = (b_v - a_v) / h_v
        n_v = int(round(pasos_exactos))
        if n_v < 1 or abs(pasos_exactos - n_v) > 1e-6:
            raise ValueError(
                f"Los métodos multipaso requieren paso uniforme: h = {h_v:g} no divide exactamente "
                f"a (b − a) = {b_v - a_v:g}. Ajusta h o define el número de subintervalos n."
            )
        h_v = (b_v - a_v) / n_v

    if n_v < min_pasos:
        raise ValueError(
            f"Se requieren al menos n ≥ {min_pasos} subintervalos para este método multipaso."
        )
    return np.linspace(a_v, b_v, n_v + 1, dtype=float), h_v, n_v


def resolver_adams_bashforth(
    f,
    a: float,
    b: float,
    y0: float,
    pasos: int = 4,
    h: float = None,
    n: int = None,
) -> dict:
    """
    Aproxima el PVI y' = f(t, y), y(a) = y0 en [a, b] con Adams-Bashforth de m pasos (2, 3 o 4),
    calculando los valores iniciales w_1, ..., w_{m-1} mediante RK4 clásico.
    """
    y0 = float(y0)
    if not np.isfinite(y0):
        raise ValueError("La condición inicial y(a) debe ser un número finito.")
    if not isinstance(pasos, (int, np.integer)) or int(pasos) not in (2, 3, 4):
        raise ValueError("El orden/pasos m de Adams-Bashforth debe ser 2, 3 o 4.")

    pasos = int(pasos)
    t_vals, h_val, n_pasos = _malla_uniforme_multipaso(a, b, min_pasos=pasos, h=h, n=n)

    w_vals = np.empty(n_pasos + 1, dtype=float)
    f_vals = np.empty(n_pasos + 1, dtype=float)
    origen = ["Inicial"]

    # Arranque con RK4 para obtener w_1, ..., w_{pasos - 1}
    res_rk4 = resolver_rk4(f, float(t_vals[0]), float(t_vals[pasos - 1]), y0, n=pasos - 1)
    w_vals[:pasos] = res_rk4["w"]
    for i in range(pasos):
        f_vals[i] = evaluar_f_seguro(f, t_vals[i], w_vals[i], etiqueta="f(t, y)")
        if i > 0:
            origen.append("RK4")

    # Avance explícito Adams-Bashforth de m pasos
    for i in range(pasos - 1, n_pasos):
        if pasos == 2:
            w_sig = w_vals[i] + (h_val / 2.0) * (3.0 * f_vals[i] - f_vals[i - 1])
        elif pasos == 3:
            w_sig = w_vals[i] + (h_val / 12.0) * (
                23.0 * f_vals[i] - 16.0 * f_vals[i - 1] + 5.0 * f_vals[i - 2]
            )
        else:
            w_sig = w_vals[i] + (h_val / 24.0) * (
                55.0 * f_vals[i]
                - 59.0 * f_vals[i - 1]
                + 37.0 * f_vals[i - 2]
                - 9.0 * f_vals[i - 3]
            )

        if not np.isfinite(w_sig) or abs(w_sig) > 1e15:
            raise ValueError(
                f"La aproximación divergió o produjo un valor no finito en i = {i + 1} (t = {t_vals[i + 1]:.6g})."
            )

        w_vals[i + 1] = w_sig
        f_vals[i + 1] = evaluar_f_seguro(f, t_vals[i + 1], w_sig, etiqueta="f(t, y)")
        origen.append("Adams-Bashforth")

    tabla = [
        {
            "i": i,
            "t_i": float(t_vals[i]),
            "w_i": float(w_vals[i]),
            "f(t_i, w_i)": float(f_vals[i]),
            "origen": origen[i],
        }
        for i in range(n_pasos + 1)
    ]

    return {
        "t": t_vals,
        "w": w_vals,
        "f_vals": f_vals,
        "h": h_val,
        "n": n_pasos,
        "pasos": pasos,
        "origen": origen,
        "tabla": tabla,
    }


if __name__ == "__main__":
    res = resolver_adams_bashforth(lambda t, y: y - t ** 2 + 1, 0.0, 2.0, 0.5, pasos=4, n=10)
    print(f"AB4 (h=0.2) w_10 = {res['w'][-1]:.6f}")

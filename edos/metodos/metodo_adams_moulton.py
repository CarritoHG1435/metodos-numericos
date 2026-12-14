"""Módulo de resolución numérica para Métodos Multipaso Implícitos de Adams-Moulton (Predictor-Corrector)."""

import numpy as np

from edos.metodos.metodo_adams_bashforth import _malla_uniforme_multipaso
from edos.metodos.metodo_rk4 import resolver_rk4
from edos.metodos.util_edos import evaluar_f_seguro


def resolver_adams_moulton(
    f,
    a: float,
    b: float,
    y0: float,
    pasos: int = 3,
    h: float = None,
    n: int = None,
) -> dict:
    """
    Aproxima el PVI y' = f(t, y), y(a) = y0 en [a, b] con Adams-Moulton de m pasos (2 o 3)
    en esquema Predictor-Corrector (PECE) del mismo orden:
    - pasos = 2 (O(h^3)): Arranque RK4 (w_1, w_2), Predictor AB3 + Corrector AM2.
    - pasos = 3 (O(h^4)): Arranque RK4 (w_1, w_2, w_3), Predictor AB4 + Corrector AM3.
    """
    y0 = float(y0)
    if not np.isfinite(y0):
        raise ValueError("La condición inicial y(a) debe ser un número finito.")
    if not isinstance(pasos, (int, np.integer)) or int(pasos) not in (2, 3):
        raise ValueError("El número de pasos m de Adams-Moulton debe ser 2 (O(h^3)) o 3 (O(h^4)).")

    pasos = int(pasos)
    n_arranque = pasos + 1  # 3 puntos iniciales (w0..w2) para AB3+AM2; 4 puntos (w0..w3) para AB4+AM3
    t_vals, h_val, n_pasos = _malla_uniforme_multipaso(a, b, min_pasos=n_arranque, h=h, n=n)

    w_vals = np.empty(n_pasos + 1, dtype=float)
    w_pred = np.full(n_pasos + 1, np.nan, dtype=float)
    f_vals = np.empty(n_pasos + 1, dtype=float)
    origen = ["Inicial"]

    # Arranque con RK4
    res_rk4 = resolver_rk4(f, float(t_vals[0]), float(t_vals[n_arranque - 1]), y0, n=n_arranque - 1)
    w_vals[:n_arranque] = res_rk4["w"]
    for i in range(n_arranque):
        f_vals[i] = evaluar_f_seguro(f, t_vals[i], w_vals[i], etiqueta="f(t, y)")
        if i > 0:
            origen.append("RK4")

    # Bucle PECE (Predecir con AB, Evaluar, Corregir con AM, Evaluar)
    for i in range(n_arranque - 1, n_pasos):
        t_sig = float(t_vals[i + 1])
        if pasos == 2:
            # Predictor AB3 -> Evaluar -> Corrector AM2 (orden O(h^3))
            wp = w_vals[i] + (h_val / 12.0) * (
                23.0 * f_vals[i] - 16.0 * f_vals[i - 1] + 5.0 * f_vals[i - 2]
            )
            fp = evaluar_f_seguro(f, t_sig, wp, etiqueta="f(t_{i+1}, w_p)")
            wc = w_vals[i] + (h_val / 12.0) * (5.0 * fp + 8.0 * f_vals[i] - f_vals[i - 1])
        else:
            # Predictor AB4 -> Evaluar -> Corrector AM3 (orden O(h^4))
            wp = w_vals[i] + (h_val / 24.0) * (
                55.0 * f_vals[i]
                - 59.0 * f_vals[i - 1]
                + 37.0 * f_vals[i - 2]
                - 9.0 * f_vals[i - 3]
            )
            fp = evaluar_f_seguro(f, t_sig, wp, etiqueta="f(t_{i+1}, w_p)")
            wc = w_vals[i] + (h_val / 24.0) * (
                9.0 * fp + 19.0 * f_vals[i] - 5.0 * f_vals[i - 1] + f_vals[i - 2]
            )

        if not (np.isfinite(wp) and np.isfinite(wc)) or abs(wc) > 1e15:
            raise ValueError(
                f"La aproximación divergió o produjo un valor no finito en i = {i + 1} (t = {t_sig:.6g})."
            )

        w_pred[i + 1] = wp
        w_vals[i + 1] = wc
        f_vals[i + 1] = evaluar_f_seguro(f, t_sig, wc, etiqueta="f(t_{i+1}, w_{i+1})")
        origen.append("Predictor-Corrector")

    tabla = [
        {
            "i": i,
            "t_i": float(t_vals[i]),
            "w_predicho": float(w_pred[i]),
            "w_corregido": float(w_vals[i]),
            "f(t_i, w_i)": float(f_vals[i]),
            "origen": origen[i],
        }
        for i in range(n_pasos + 1)
    ]

    return {
        "t": t_vals,
        "w": w_vals,
        "w_pred": w_pred,
        "f_vals": f_vals,
        "h": h_val,
        "n": n_pasos,
        "pasos": pasos,
        "orden": pasos + 1,
        "esquema": "AB3 + AM2" if pasos == 2 else "AB4 + AM3",
        "origen": origen,
        "tabla": tabla,
    }


if __name__ == "__main__":
    res = resolver_adams_moulton(lambda t, y: y - t ** 2 + 1, 0.0, 2.0, 0.5, pasos=3, n=10)
    print(f"AB4+AM3 (h=0.2) w_10 = {res['w'][-1]:.6f}")

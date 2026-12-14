"""Módulo de resolución numérica para Runge-Kutta-Fehlberg (RKF45 — Paso Adaptativo)."""

import numpy as np

from edos.metodos.util_edos import evaluar_f_seguro


def resolver_rkf45(
    f,
    a: float,
    b: float,
    y0: float,
    tol: float = 1e-5,
    h_max: float = 0.25,
    h_min: float = 1e-5,
    max_iter: int = 5000,
) -> dict:
    """
    Aproxima la solución del PVI y' = f(t, y), y(a) = y0 en [a, b] mediante RKF45
    (par embebido RK4 / RK5 con control adaptativo de paso h según Burden y Faires).

    Retorna:
        dict con llaves:
        - "t": np.ndarray de nodos aceptados t_0, ..., t_k
        - "w": np.ndarray de aproximaciones aceptadas w_0, ..., w_k (orden 4)
        - "w_rk5": np.ndarray de aproximaciones RK5 correspondientes en los pasos aceptados
        - "pasos_h": np.ndarray de tamaños de paso h usados en cada avance aceptado
        - "rechazos": número total de pasos rechazados
        - "tabla": lista de dicts con cada intento (aceptado o rechazado)
    """
    a, b, y0 = float(a), float(b), float(y0)
    tol, h_max, h_min = float(tol), float(h_max), float(h_min)
    max_iter = int(max_iter)

    if not all(np.isfinite(v) for v in (a, b, y0, tol, h_max, h_min)):
        raise ValueError("Todos los parámetros numéricos deben ser finitos.")
    if a >= b:
        raise ValueError("El extremo inicial a debe ser estrictamente menor que b.")
    if tol <= 0.0:
        raise ValueError("La tolerancia ε debe ser estrictamente positiva.")
    if h_min <= 0.0 or h_max <= 0.0:
        raise ValueError("Los límites de paso h_min y h_max deben ser estrictamente positivos.")
    if h_min > h_max:
        raise ValueError("El paso mínimo h_min no puede ser mayor que el paso máximo h_max.")

    t = a
    w = y0
    h = min(h_max, b - a)

    t_aceptados = [t]
    w_aceptados = [w]
    w_rk5_aceptados = [w]
    pasos_h_aceptados = []
    rechazos = 0
    paso_aceptado_idx = 0
    eps_fin = 1e-12 * max(1.0, abs(b - a), abs(b))

    tabla = [
        {
            "paso": 0,
            "t_i": t,
            "h": np.nan,
            "w_rk4": w,
            "w_rk5": np.nan,
            "R": np.nan,
            "q": np.nan,
            "estado": "Inicial",
        }
    ]

    for intento in range(max_iter):
        if b - t <= eps_fin:
            break

        es_ultimo = False
        if t + h >= b - eps_fin:
            h = b - t
            es_ultimo = True

        k1 = h * evaluar_f_seguro(f, t, w, etiqueta="k₁")
        k2 = h * evaluar_f_seguro(f, t + 0.25 * h, w + 0.25 * k1, etiqueta="k₂")
        k3 = h * evaluar_f_seguro(
            f,
            t + (3.0 / 8.0) * h,
            w + (3.0 / 32.0) * k1 + (9.0 / 32.0) * k2,
            etiqueta="k₃",
        )
        k4 = h * evaluar_f_seguro(
            f,
            t + (12.0 / 13.0) * h,
            w + (1932.0 / 2197.0) * k1 - (7200.0 / 2197.0) * k2 + (7296.0 / 2197.0) * k3,
            etiqueta="k₄",
        )
        k5 = h * evaluar_f_seguro(
            f,
            t + h,
            w + (439.0 / 216.0) * k1 - 8.0 * k2 + (3680.0 / 513.0) * k3 - (845.0 / 4104.0) * k4,
            etiqueta="k₅",
        )
        k6 = h * evaluar_f_seguro(
            f,
            t + 0.5 * h,
            w
            - (8.0 / 27.0) * k1
            + 2.0 * k2
            - (3544.0 / 2565.0) * k3
            + (1859.0 / 4104.0) * k4
            - (11.0 / 40.0) * k5,
            etiqueta="k₆",
        )

        w_rk4 = (
            w
            + (25.0 / 216.0) * k1
            + (1408.0 / 2565.0) * k3
            + (2197.0 / 4104.0) * k4
            - 0.2 * k5
        )
        w_rk5 = (
            w
            + (16.0 / 135.0) * k1
            + (6656.0 / 12825.0) * k3
            + (28561.0 / 56430.0) * k4
            - (9.0 / 50.0) * k5
            + (2.0 / 55.0) * k6
        )

        if not (np.isfinite(w_rk4) and np.isfinite(w_rk5)) or abs(w_rk4) > 1e15:
            raise ValueError(f"La aproximación divergió o produjo valores no finitos cerca de t = {t:.6g}.")

        R = abs(w_rk5 - w_rk4) / h
        if R == 0.0:
            q_raw = 4.0
        else:
            q_raw = 0.84 * (tol / R) ** 0.25
        q_acotado = min(max(q_raw, 0.1), 4.0)

        if R <= tol:
            paso_aceptado_idx += 1
            t = b if es_ultimo else (t + h)
            w = w_rk4
            t_aceptados.append(t)
            w_aceptados.append(w)
            w_rk5_aceptados.append(w_rk5)
            pasos_h_aceptados.append(h)

            tabla.append(
                {
                    "paso": paso_aceptado_idx,
                    "t_i": t,
                    "h": h,
                    "w_rk4": w_rk4,
                    "w_rk5": w_rk5,
                    "R": R,
                    "q": np.nan if es_ultimo else q_raw,
                    "estado": "Aceptado",
                }
            )

            if es_ultimo:
                break

            h = min(q_acotado * h, h_max)
            if t + h > b:
                h = b - t
        else:
            rechazos += 1
            tabla.append(
                {
                    "paso": paso_aceptado_idx + 1,
                    "t_i": t + h,
                    "h": h,
                    "w_rk4": w_rk4,
                    "w_rk5": w_rk5,
                    "R": R,
                    "q": q_raw,
                    "estado": "Rechazado",
                }
            )

            h_nuevo = q_acotado * h
            if h_nuevo < h_min:
                raise ValueError(
                    f"Paso mínimo h_min = {h_min:.2e} excedido en t = {t:.6g} "
                    f"(se requería h ≈ {h_nuevo:.2e} para tolerancia ε = {tol:.2e})."
                )
            h = h_nuevo
    else:
        raise ValueError(
            f"Se alcanzó el límite máximo de {max_iter} intentos sin llegar a b = {b:.6g}."
        )

    return {
        "t": np.asarray(t_aceptados, dtype=float),
        "w": np.asarray(w_aceptados, dtype=float),
        "w_rk5": np.asarray(w_rk5_aceptados, dtype=float),
        "pasos_h": np.asarray(pasos_h_aceptados, dtype=float),
        "rechazos": rechazos,
        "tol": tol,
        "h_max": h_max,
        "h_min": h_min,
        "tabla": tabla,
    }


if __name__ == "__main__":
    res = resolver_rkf45(lambda t, y: y - t ** 2 + 1, 0.0, 2.0, 0.5, tol=1e-5, h_max=0.25, h_min=1e-5)
    print(f"RKF45: {len(res['t']) - 1} pasos, {res['rechazos']} rechazos, w(2) = {res['w'][-1]:.7f}")

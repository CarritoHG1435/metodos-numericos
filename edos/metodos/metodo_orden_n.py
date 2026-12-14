"""Módulo de resolución numérica para EDOs de Orden n mediante Sistemas de EDOs de 1er Orden."""

import numpy as np

from edos.metodos.util_edos import construir_malla_t


def resolver_edo_orden_n(
    F_num,
    orden: int,
    a: float,
    b: float,
    condiciones_iniciales: list,
    h: float = None,
    n: int = None,
    metodo: str = "rk4",
) -> dict:
    """
    Reduce la EDO explícita y^(n) = F(t, y, y', ..., y^(n-1)) al sistema de primer orden:
        u_1' = u_2,  u_2' = u_3,  ...,  u_{n-1}' = u_n,  u_n' = F(t, u_1, ..., u_n)
    con u(a) = [y(a), y'(a), ..., y^(n-1)(a)] y lo resuelve vectorialmente con RK4 o Euler.
    """
    orden = int(orden)
    if orden < 2:
        raise ValueError("El orden de la EDO debe ser al menos 2.")

    metodo = str(metodo).lower().strip()
    if metodo not in ("rk4", "euler"):
        raise ValueError("El método vectorial debe ser 'rk4' o 'euler'.")

    u0 = np.asarray([float(v) for v in condiciones_iniciales], dtype=float)
    if u0.shape != (orden,) or not np.all(np.isfinite(u0)):
        raise ValueError(f"Se requieren exactamente {orden} condiciones iniciales finitas.")

    t_vals, h_base, n_pasos = construir_malla_t(a, b, h=h, n=n)

    def f_vec(t_val: float, u_vec: np.ndarray) -> np.ndarray:
        try:
            ult = float(F_num(float(t_val), u_vec))
        except Exception as exc:
            raise ValueError(
                f"No se pudo evaluar F(t, u) en t = {float(t_val):.6g}: {exc}"
            ) from exc
        if not np.isfinite(ult):
            raise ValueError(f"F(t, u) produjo un valor no finito en t = {float(t_val):.6g}.")
        res_v = np.empty(orden, dtype=float)
        res_v[:-1] = u_vec[1:]
        res_v[-1] = ult
        return res_v

    U = np.empty((n_pasos + 1, orden), dtype=float)
    U[0] = u0

    for i in range(n_pasos):
        ti = float(t_vals[i])
        wi = U[i]
        hi = float(t_vals[i + 1] - t_vals[i])

        if metodo == "euler":
            w_sig = wi + hi * f_vec(ti, wi)
        else:
            k1 = hi * f_vec(ti, wi)
            k2 = hi * f_vec(ti + 0.5 * hi, wi + 0.5 * k1)
            k3 = hi * f_vec(ti + 0.5 * hi, wi + 0.5 * k2)
            k4 = hi * f_vec(ti + hi, wi + k3)
            w_sig = wi + (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0

        if not np.all(np.isfinite(w_sig)) or np.max(np.abs(w_sig)) > 1e15:
            raise ValueError(
                f"El sistema divergió o produjo valores no finitos en el paso i = {i + 1} (t = {t_vals[i + 1]:.6g})."
            )
        U[i + 1] = w_sig

    nombres_cols = [
        "u₁ = y(tᵢ)" if k == 0 else ("u₂ = y'(tᵢ)" if k == 1 else f"u_{k + 1} = y^({k})(tᵢ)")
        for k in range(orden)
    ]
    tabla = []
    for i in range(n_pasos + 1):
        fila = {"i": i, "t_i": float(t_vals[i])}
        for k, col_nom in enumerate(nombres_cols):
            fila[col_nom] = float(U[i, k])
        tabla.append(fila)

    return {
        "t": t_vals,
        "U": U,
        "h": h_base,
        "n": n_pasos,
        "orden": orden,
        "metodo": metodo,
        "columnas_estado": nombres_cols,
        "tabla": tabla,
    }


if __name__ == "__main__":
    # Ejemplo 1 de orden_n.md: péndulo theta'' = -9.81 * sin(theta) en [0, 0.5], h = 0.1
    r_pend = resolver_edo_orden_n(lambda t, u: -9.81 * np.sin(u[0]), 2, 0.0, 0.5, [0.5, 0.0], n=5, metodo="rk4")
    print(f"Péndulo RK4 (t=0.5): theta={r_pend['U'][-1, 0]:.6f}, omega={r_pend['U'][-1, 1]:.6f}")

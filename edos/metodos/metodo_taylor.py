"""Módulo de resolución numérica para el Método de Taylor de Orden n (Orden O(h^n))."""

import math
import numpy as np
import sympy as sp

from edos.metodos.util_edos import construir_malla_t, parsear_edo_1er_orden


def _etiqueta_derivada(k: int) -> str:
    """Devuelve una etiqueta legible para la k-ésima derivada total de f(t, y)."""
    if k == 0:
        return "f(tᵢ, wᵢ)"
    if k == 1:
        return "f'(tᵢ, wᵢ)"
    if k == 2:
        return "f''(tᵢ, wᵢ)"
    if k == 3:
        return "f'''(tᵢ, wᵢ)"
    return f"f^({k})(tᵢ, wᵢ)"


def calcular_derivadas_totales(expr_f, orden: int) -> list:
    """
    Calcula simbólicamente [f, f', f'', ..., f^(orden-1)] usando la regla de la cadena
    con dy/dt = f(t, y):
        f^(k)(t, y) = ∂f^(k-1)/∂t + (∂f^(k-1)/∂y) * f(t, y)
    """
    if not isinstance(orden, (int, np.integer)) or int(orden) < 1:
        raise ValueError("El orden de Taylor debe ser un entero mayor o igual a 1.")
    orden = int(orden)

    if isinstance(expr_f, str):
        _, f0 = parsear_edo_1er_orden(expr_f)
    else:
        f0 = sp.sympify(expr_f)

    sym_t, sym_y = sp.symbols("t y")
    extras = f0.free_symbols - {sym_t, sym_y}
    if extras:
        nombres = ", ".join(sorted(str(s) for s in extras))
        raise ValueError(
            f"Variables no reconocidas en f(t, y): {nombres}. Usa únicamente 't' y 'y'."
        )

    derivadas = [f0]
    for _ in range(1, orden):
        prev = derivadas[-1]
        d_sig = sp.diff(prev, sym_t) + sp.diff(prev, sym_y) * f0
        if sp.count_ops(d_sig) <= 60:
            d_sig = sp.expand(d_sig)
        derivadas.append(d_sig)

    return derivadas


def resolver_taylor(
    expr_f,
    a: float,
    b: float,
    y0: float,
    orden: int = 2,
    h: float = None,
    n: int = None,
) -> dict:
    """
    Aproxima la solución del PVI y' = f(t, y), y(a) = y0 en [a, b] con Taylor de orden p:
        w_0 = y0
        T^(p)(t_i, w_i) = sum_{k=0}^{p-1} (h^k / (k + 1)!) * f^(k)(t_i, w_i)
        w_{i+1} = w_i + h * T^(p)(t_i, w_i)

    Retorna:
        dict con llaves:
        - "t": np.ndarray de nodos t_0, ..., t_N
        - "w": np.ndarray de aproximaciones w_0, ..., w_N
        - "h": tamaño de paso base
        - "n": número total de pasos ejecutados
        - "orden": orden de Taylor aplicado (p)
        - "derivadas_expr": lista de expresiones SymPy [f, f', ..., f^(p-1)]
        - "columnas_derivadas": lista de nombres de columna para las derivadas en tabla
        - "tabla": lista de dicts por paso
    """
    y0 = float(y0)
    if not np.isfinite(y0):
        raise ValueError("La condición inicial y(a) debe ser un número finito.")

    orden = int(orden)
    derivadas_expr = calcular_derivadas_totales(expr_f, orden)
    t_vals, h_base, n_pasos = construir_malla_t(a, b, h=h, n=n)

    sym_t, sym_y = sp.symbols("t y")
    funcs_d = [sp.lambdify((sym_t, sym_y), d_expr, modules="numpy") for d_expr in derivadas_expr]
    factoriales = [math.factorial(k + 1) for k in range(orden)]
    nombres_col_d = [_etiqueta_derivada(k) for k in range(orden)]
    col_T = f"T^({orden})(tᵢ, wᵢ)"
    col_inc = f"h·T^({orden})"

    w_vals = np.empty(n_pasos + 1, dtype=float)
    w_vals[0] = y0
    tabla = []

    for i in range(n_pasos):
        ti = float(t_vals[i])
        wi = float(w_vals[i])
        hi = float(t_vals[i + 1] - t_vals[i])

        vals_d = []
        for k, fn_d in enumerate(funcs_d):
            try:
                val = float(fn_d(ti, wi))
            except Exception as exc:
                raise ValueError(
                    f"No se pudo evaluar {nombres_col_d[k]} en t = {ti:.6g}, w = {wi:.6g}: {exc}"
                ) from exc
            if not np.isfinite(val):
                raise ValueError(
                    f"{nombres_col_d[k]} produjo un valor no finito en t = {ti:.6g}, w = {wi:.6g}."
                )
            vals_d.append(val)

        T_val = sum((hi ** k / factoriales[k]) * vals_d[k] for k in range(orden))
        inc = hi * T_val
        w_sig = wi + inc
        if not np.isfinite(w_sig) or abs(w_sig) > 1e15:
            raise ValueError(
                f"La aproximación divergió o produjo un valor no finito en el paso i = {i + 1} (t = {t_vals[i + 1]:.6g})."
            )

        w_vals[i + 1] = w_sig
        fila = {"i": i, "t_i": ti, "w_i": wi}
        for nombre_c, val in zip(nombres_col_d, vals_d):
            fila[nombre_c] = val
        fila[col_T] = T_val
        fila[col_inc] = inc
        fila["w_{i+1}"] = w_sig
        tabla.append(fila)

    # Fila final en t_N
    tn = float(t_vals[-1])
    wn = float(w_vals[-1])
    fila_final = {"i": n_pasos, "t_i": tn, "w_i": wn}
    for nombre_c, fn_d in zip(nombres_col_d, funcs_d):
        try:
            val = float(fn_d(tn, wn))
            fila_final[nombre_c] = val if np.isfinite(val) else np.nan
        except Exception:
            fila_final[nombre_c] = np.nan
    fila_final[col_T] = np.nan
    fila_final[col_inc] = np.nan
    fila_final["w_{i+1}"] = np.nan
    tabla.append(fila_final)

    return {
        "t": t_vals,
        "w": w_vals,
        "h": h_base,
        "n": n_pasos,
        "orden": orden,
        "derivadas_expr": derivadas_expr,
        "columnas_derivadas": nombres_col_d,
        "col_T": col_T,
        "col_inc": col_inc,
        "tabla": tabla,
    }


if __name__ == "__main__":
    # Ejemplo de edos/docs/taylor.md: y' = y - t^2 + 1 en [0, 2], y(0) = 0.5, h = 0.5
    for ord_p in (2, 4):
        r = resolver_taylor("y - t**2 + 1", 0.0, 2.0, 0.5, orden=ord_p, h=0.5)
        print(f"Taylor orden {ord_p} (h=0.5): w_4 = {r['w'][-1]:.8f}")

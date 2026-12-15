"""Integración numérica múltiple (2D y 3D) mediante la Regla de Simpson 1/3 compuesta."""

import numpy as np
import pandas as pd
import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)

_TRANSF = standard_transformations + (
    implicit_multiplication_application,
    convert_xor,
)


def parsear_multivar(texto: str, nombres_vars: tuple[str, ...]):
    """
    Convierte una expresión en variables dadas (ej. ('x', 'y') o ('x', 'y', 'z'))
    a una función NumPy evaluable y su expresión SymPy.
    """
    if not texto or not str(texto).strip():
        raise ValueError("La expresión matemática no puede estar vacía.")
    if "=" in str(texto):
        raise ValueError("Ingresa únicamente la expresión matemática (sin el signo '=').")

    syms = [sp.Symbol(v) for v in nombres_vars]
    locales = {v: s for v, s in zip(nombres_vars, syms)}
    locales.update({"e": sp.E, "pi": sp.pi, "sen": sp.sin, "ln": sp.log})

    expr = parse_expr(str(texto).strip(), local_dict=locales, transformations=_TRANSF)
    extras = expr.free_symbols - set(syms)
    if extras:
        extra_str = ", ".join(sorted(str(s) for s in extras))
        permitidas = ", ".join(nombres_vars) if nombres_vars else "(constante)"
        raise ValueError(
            f"Variables no reconocidas: {extra_str}. Variables permitidas aquí: {permitidas}."
        )

    fn_raw = sp.lambdify(syms, expr, modules="numpy")

    def fn(*args):
        res = fn_raw(*args)
        if np.ndim(res) == 0:
            val = float(res)
            if not np.isfinite(val):
                raise ValueError(f"La expresión '{texto}' produjo un valor no finito.")
            return val
        arr = np.asarray(res, dtype=float)
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"La expresión '{texto}' produjo valores no finitos.")
        return arr

    return fn, expr


def pesos_simpson13(n: int) -> np.ndarray:
    """Devuelve el vector de pesos de Simpson 1/3 compuesto [1, 4, 2, 4, ..., 4, 1] para n par."""
    n = int(n)
    if n < 2 or n % 2 != 0:
        raise ValueError(f"El número de subintervalos debe ser un entero par ≥ 2 (recibido: {n}).")
    w = np.full(n + 1, 2.0, dtype=float)
    w[0] = 1.0
    w[-1] = 1.0
    w[1:n:2] = 4.0
    return w


def simpson_doble(f_xy, a: float, b: float, c_fn, d_fn, n: int = 4, m: int = 4) -> dict:
    """
    Aproxima la integral doble con límites constantes o variables:
        I = int_a^b int_{c(x)}^{d(x)} f(x, y) dy dx
    mediante Simpson 1/3 compuesto (n y m pares).
    """
    a, b = float(a), float(b)
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError("Los límites a y b deben ser números finitos.")
    if a == b:
        raise ValueError("Los límites a y b deben ser distintos.")

    wx = pesos_simpson13(n)
    wy = pesos_simpson13(m)
    hx = (b - a) / n
    xs = np.linspace(a, b, n + 1)

    X_grid = np.empty((n + 1, m + 1), dtype=float)
    Y_grid = np.empty((n + 1, m + 1), dtype=float)
    Z_grid = np.empty((n + 1, m + 1), dtype=float)

    filas = []
    suma_ext = 0.0

    for i, xi in enumerate(xs):
        ci = float(c_fn(xi))
        di = float(d_fn(xi))
        hy_i = (di - ci) / m
        ys_i = np.linspace(ci, di, m + 1)

        f_vals = np.array([float(f_xy(xi, yj)) for yj in ys_i], dtype=float)
        X_grid[i, :] = xi
        Y_grid[i, :] = ys_i
        Z_grid[i, :] = f_vals

        j_xi = float((hy_i / 3.0) * np.dot(wy, f_vals))
        suma_ext += wx[i] * j_xi
        filas.append(
            {
                "i": i,
                "xᵢ": xi,
                "c(xᵢ)": ci,
                "d(xᵢ)": di,
                "h_{y,i}": hy_i,
                "wᵢ": int(wx[i]),
                "J(xᵢ) = ∫ f(xᵢ, y) dy": j_xi,
            }
        )

    integral = float((hx / 3.0) * suma_ext)
    return {
        "integral": integral,
        "h_x": hx,
        "n": int(n),
        "m": int(m),
        "evaluaciones": (int(n) + 1) * (int(m) + 1),
        "X_grid": X_grid,
        "Y_grid": Y_grid,
        "Z_grid": Z_grid,
        "df_rebanadas": pd.DataFrame(filas),
    }


def simpson_triple(
    f_xyz,
    a: float,
    b: float,
    c_fn,
    d_fn,
    alpha_fn,
    beta_fn,
    n: int = 4,
    m: int = 4,
    l: int = 4,
) -> dict:
    """
    Aproxima la integral triple con límites constantes o variables:
        I = int_a^b int_{c(x)}^{d(x)} int_{alpha(x,y)}^{beta(x,y)} f(x, y, z) dz dy dx
    mediante Simpson 1/3 compuesto (n, m y l pares).
    """
    a, b = float(a), float(b)
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError("Los límites a y b deben ser números finitos.")
    if a == b:
        raise ValueError("Los límites a y b deben ser distintos.")

    wx = pesos_simpson13(n)
    wy = pesos_simpson13(m)
    wz = pesos_simpson13(l)
    hx = (b - a) / n
    xs = np.linspace(a, b, n + 1)

    filas = []
    suma_x = 0.0

    for i, xi in enumerate(xs):
        ci = float(c_fn(xi))
        di = float(d_fn(xi))
        hy_i = (di - ci) / m
        ys_i = np.linspace(ci, di, m + 1)

        suma_y = 0.0
        for j, yj in enumerate(ys_i):
            al = float(alpha_fn(xi, yj))
            be = float(beta_fn(xi, yj))
            hz_ij = (be - al) / l
            zs_ij = np.linspace(al, be, l + 1)
            f_vals = np.array([float(f_xyz(xi, yj, zk)) for zk in zs_ij], dtype=float)
            k_ij = float((hz_ij / 3.0) * np.dot(wz, f_vals))
            suma_y += wy[j] * k_ij

        g_xi = float((hy_i / 3.0) * suma_y)
        suma_x += wx[i] * g_xi
        filas.append(
            {
                "i": i,
                "xᵢ": xi,
                "c(xᵢ)": ci,
                "d(xᵢ)": di,
                "wᵢ": int(wx[i]),
                "G(xᵢ) = ∬ f(xᵢ, y, z) dz dy": g_xi,
            }
        )

    integral = float((hx / 3.0) * suma_x)
    return {
        "integral": integral,
        "h_x": hx,
        "n": int(n),
        "m": int(m),
        "l": int(l),
        "evaluaciones": (int(n) + 1) * (int(m) + 1) * (int(l) + 1),
        "df_rebanadas": pd.DataFrame(filas),
    }

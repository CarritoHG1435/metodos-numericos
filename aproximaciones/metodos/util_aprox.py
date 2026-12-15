"""Utilidades compartidas para Aproximación por Mínimos Cuadrados (discretos y continuos)."""

import os
import re
import numpy as np
import sympy as sp
from sympy.parsing.sympy_parser import (
    convert_xor,
    implicit_multiplication_application,
    parse_expr,
    standard_transformations,
)

_TRANSFORMACIONES_APROX = standard_transformations + (
    implicit_multiplication_application,
    convert_xor,
)


def parsear_funcion_x(texto: str):
    """
    Convierte una expresión f(x) en función NumPy vectorizada y expresión SymPy.
    Admite multiplicación implícita, '^', 'e', 'pi', 'sen', 'ln'.
    """
    if not texto or not texto.strip():
        raise ValueError("La expresión matemática no puede estar vacía.")
    if "=" in texto:
        raise ValueError("Ingresa únicamente la expresión en x (sin el signo '=').")

    sym_x = sp.Symbol("x")
    locales = {"x": sym_x, "e": sp.E, "pi": sp.pi, "sen": sp.sin, "ln": sp.log}
    expr = parse_expr(texto.strip(), local_dict=locales, transformations=_TRANSFORMACIONES_APROX)

    extras = expr.free_symbols - {sym_x}
    if extras:
        nombres = ", ".join(sorted(str(s) for s in extras))
        raise ValueError(
            f"Variables no reconocidas: {nombres}. Usa únicamente 'x' como variable independiente."
        )

    func_raw = sp.lambdify(sym_x, expr, modules="numpy")

    def f_num(x_val):
        res = func_raw(x_val)
        if np.ndim(x_val) == 0:
            return float(res)
        arr = np.asarray(res, dtype=float)
        if arr.ndim == 0:
            return np.full_like(np.asarray(x_val, dtype=float), float(arr), dtype=float)
        return arr

    return f_num, expr


def validar_puntos_xy(xs, ys, min_puntos: int = 2):
    """Valida listas de coordenadas (x_i, y_i) finitas y con longitud >= min_puntos."""
    if len(xs) != len(ys):
        raise ValueError("Las listas de x y y deben tener la misma longitud.")
    if len(xs) < min_puntos:
        raise ValueError(f"Se requieren al menos {min_puntos} puntos (xᵢ, yᵢ).")

    x_arr = np.asarray([float(v) for v in xs], dtype=float)
    y_arr = np.asarray([float(v) for v in ys], dtype=float)
    if not (np.all(np.isfinite(x_arr)) and np.all(np.isfinite(y_arr))):
        raise ValueError("Todas las coordenadas (xᵢ, yᵢ) deben ser números finitos.")
    return x_arr, y_arr


def metricas_ajuste(y_real, y_pred) -> dict:
    """Calcula el error cuadrático E (SSE), RMSE y coeficiente de determinación R²."""
    yr = np.asarray(y_real, dtype=float)
    yp = np.asarray(y_pred, dtype=float)
    residuos = yr - yp
    sse = float(np.sum(residuos ** 2))
    rmse = float(np.sqrt(sse / len(yr)))
    sst = float(np.sum((yr - np.mean(yr)) ** 2))
    r2 = (1.0 - sse / sst) if sst > 1e-15 else (1.0 if sse <= 1e-15 else 0.0)
    return {
        "residuos": residuos,
        "E": sse,
        "rmse": rmse,
        "r2": r2,
    }


def integral_numerica(f, a: float, b: float, paneles: int = 32) -> float:
    """Integra f(x) en [a, b] con Gauss-Legendre compuesto de 32 nodos por panel."""
    nodos_ref, pesos_ref = np.polynomial.legendre.leggauss(32)
    bordes = np.linspace(float(a), float(b), int(paneles) + 1)
    total = 0.0
    for i in range(int(paneles)):
        lo, hi = bordes[i], bordes[i + 1]
        mid = 0.5 * (hi + lo)
        half = 0.5 * (hi - lo)
        xs_eval = mid + half * nodos_ref
        ys_eval = f(xs_eval)
        if np.ndim(ys_eval) == 0:
            ys_eval = np.full_like(xs_eval, float(ys_eval), dtype=float)
        ys_eval = np.asarray(ys_eval, dtype=float)
        if not np.all(np.isfinite(ys_eval)):
            raise ValueError(f"La función produjo valores no finitos al integrar en [{a:g}, {b:g}].")
        total += float(half * np.dot(pesos_ref, ys_eval))
    return float(total)


def expr_aprox_a_html(expr, lhs: str = "g(x)") -> str:
    """Convierte una expresión SymPy a HTML legible para títulos de Plotly."""
    texto = sp.latex(expr)
    texto = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", texto)
    texto = re.sub(r"\^([a-zA-Z0-9])", r"<sup>\1</sup>", texto)
    texto = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", texto)
    texto = re.sub(r"_([a-zA-Z0-9])", r"<sub>\1</sub>", texto)
    texto = texto.replace(r"\cdot", "·").replace(r"\left(", "(").replace(r"\right)", ")")
    texto = texto.replace("\\", "")
    return f"<i>{lhs} = {texto}</i>"


def redondear_polinomio_sympy(coeficientes, var_sym=None, decimales: int = 6):
    """Construye la expresión SymPy P_n(x) redondeada a 'decimales' cifras para presentación."""
    sym_x = sp.Symbol("x") if var_sym is None else var_sym
    expr = sp.Integer(0)
    for j, cj in enumerate(coeficientes):
        c_red = round(float(cj), decimales)
        if c_red != 0.0 or len(coeficientes) == 1:
            expr += sp.Float(c_red) * (sym_x ** j)
    return sp.expand(expr)


def cargar_doc_aprox(nombre_archivo: str) -> str:
    """Lee un apunte Markdown dentro de aproximaciones/docs/."""
    ruta = os.path.join(os.path.dirname(os.path.dirname(__file__)), "docs", nombre_archivo)
    with open(ruta, "r", encoding="utf-8") as archivo:
        return archivo.read()


def parsear_escalar_opcional(texto: str):
    """Convierte una cadena opcional (ej. '2.5', 'pi/2') en float finito, o None si está vacía."""
    if not texto or not texto.strip():
        return None
    locales = {"e": sp.E, "pi": sp.pi, "sen": sp.sin, "ln": sp.log}
    expr = parse_expr(texto.strip(), local_dict=locales, transformations=_TRANSFORMACIONES_APROX)
    if expr.free_symbols:
        raise ValueError("El punto x* a evaluar debe ser una constante numérica (sin variables).")
    val = complex(sp.N(expr))
    if abs(val.imag) > 1e-12 or not np.isfinite(val.real):
        raise ValueError("El punto x* a evaluar debe ser un número real finito.")
    return float(val.real)


def extraer_xy_desde_df(df):
    """Extrae listas limpias (xs, ys) desde el DataFrame del editor validando celdas vacías."""
    if df is None or df.empty:
        raise ValueError("Debes ingresar al menos los puntos mínimos requeridos en la tabla.")
    if df["x"].isna().any() or df["y"].isna().any():
        raise ValueError("Todas las filas usadas deben tener valores numéricos en xᵢ y en yᵢ.")
    return [float(v) for v in df["x"].tolist()], [float(v) for v in df["y"].tolist()]

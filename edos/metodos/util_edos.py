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

_TRANSFORMACIONES_EDO = standard_transformations + (
    implicit_multiplication_application,
    convert_xor,
)


def _normalizar_primas_edo(texto: str) -> str:
    """Convierte notación con primas (y', y'', y''', y'''') a alias y1, y2, y3, y4."""
    limpio = texto.replace("\u2032", "'").replace("\u2019", "'").replace("`", "'")
    return re.sub(
        r"(?<![a-zA-Z_])y('+)(?=[a-zA-Z0-9_(]?)",
        lambda m: f"y{len(m.group(1))} ",
        limpio,
    )


def _parsear_expresion_sympy(texto: str, locales: dict):
    """Parsea una expresión matemática admitiendo multiplicación implícita, '^', sen y ln."""
    if "=" in texto:
        raise ValueError("Ingresa únicamente el lado derecho de la ecuación (sin el signo '=').")
    base_locales = {"e": sp.E, "pi": sp.pi, "sen": sp.sin, "ln": sp.log, **locales}
    return parse_expr(texto, local_dict=base_locales, transformations=_TRANSFORMACIONES_EDO)


def parsear_edo_1er_orden(texto: str):
    """
    Convierte una expresión de y' = f(t, y) en función evaluable f(t, y) y expresión SymPy.

    Variables permitidas: 't' (independiente) y 'y' (dependiente).
    """
    if not texto or not texto.strip():
        raise ValueError("La expresión de f(t, y) no puede estar vacía.")

    sym_t, sym_y = sp.symbols("t y")
    expr = _parsear_expresion_sympy(texto, {"t": sym_t, "y": sym_y})

    extras = expr.free_symbols - {sym_t, sym_y}
    if extras:
        nombres = ", ".join(sorted(str(s) for s in extras))
        raise ValueError(
            f"Variables no reconocidas: {nombres}. Usa únicamente 't' y 'y' para f(t, y)."
        )

    func_raw = sp.lambdify((sym_t, sym_y), expr, modules="numpy")

    def f_num(t_val, y_val):
        res = func_raw(t_val, y_val)
        if np.ndim(t_val) == 0 and np.ndim(y_val) == 0:
            return float(res)
        return np.asarray(res, dtype=float)

    return f_num, expr


def parsear_edo_orden_n(texto: str, orden: int):
    """
    Convierte una EDO explícita y^(n) = F(t, y, y', ..., y^(n-1)) a función NumPy y expresión SymPy.

    Alias soportados para las derivadas:
    - y, y0, u1         -> y(t)
    - y', yp, dy, y1, u2    -> y'(t)
    - y'', ypp, d2y, y2, u3 -> y''(t)
    - y''' / y{k}, u{k+1}   -> y^(k)(t)
    """
    orden = int(orden)
    if orden < 2:
        raise ValueError("El orden de la EDO debe ser al menos 2.")
    if not texto or not texto.strip():
        raise ValueError("La expresión de F(t, y, y', ...) no puede estar vacía.")

    sym_t = sp.Symbol("t")
    u_syms = [sp.Symbol(f"u{i}") for i in range(1, orden + 1)]
    locales = {"t": sym_t}
    for idx, sym_u in enumerate(u_syms):
        locales[f"u{idx + 1}"] = sym_u
        locales[f"y{idx}"] = sym_u
    locales["y"] = u_syms[0]
    if orden >= 2:
        locales["yp"] = u_syms[1]
        locales["dy"] = u_syms[1]
    if orden >= 3:
        locales["ypp"] = u_syms[2]
        locales["d2y"] = u_syms[2]

    texto_norm = _normalizar_primas_edo(texto)
    expr = _parsear_expresion_sympy(texto_norm, locales)
    permitidos = {sym_t, *u_syms}
    extras = expr.free_symbols - permitidos
    if extras:
        nombres = ", ".join(sorted(str(s) for s in extras))
        raise ValueError(
            f"Símbolos no permitidos: {nombres}. Para orden {orden} usa 't', 'y' y derivadas hasta orden {orden - 1} "
            f"(ej. y', yp, y1, y''/y2, ..., u1..u{orden})."
        )

    func_raw = sp.lambdify((sym_t, *u_syms), expr, modules="numpy")

    def F_num(t_val, u_vec):
        args = [float(t_val)] + [float(v) for v in u_vec]
        return float(func_raw(*args))

    return F_num, expr, u_syms


def evaluar_f_seguro(f, t_val: float, y_val: float, etiqueta: str = "f(t, y)") -> float:
    """Evalúa f(t, y) validando excepciones de dominio y finitud del resultado."""
    try:
        val = float(f(float(t_val), float(y_val)))
    except Exception as exc:
        raise ValueError(
            f"No se pudo evaluar {etiqueta} en t = {float(t_val):.6g}, y = {float(y_val):.6g}: {exc}"
        ) from exc
    if not np.isfinite(val):
        raise ValueError(
            f"{etiqueta} produjo un valor no finito en t = {float(t_val):.6g}, y = {float(y_val):.6g}."
        )
    return val


def validar_pvi(a: float, b: float, h: float = None, n: int = None):
    """Valida los parámetros básicos del intervalo [a, b] y el paso h o número de subintervalos n."""
    a = float(a)
    b = float(b)
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError("Los extremos del intervalo [a, b] deben ser finitos.")
    if a >= b:
        raise ValueError("El extremo inicial a debe ser estrictamente menor que b.")

    if n is not None:
        n = int(n)
        if n < 1:
            raise ValueError("El número de pasos n debe ser al menos 1.")
        h = (b - a) / n
        return a, b, h, n

    if h is not None:
        h = float(h)
        if not np.isfinite(h) or h <= 0:
            raise ValueError("El tamaño de paso h debe ser estrictamente positivo.")
        if h > (b - a) + 1e-12:
            raise ValueError("El tamaño de paso h no puede exceder la longitud del intervalo (b - a).")
        n_calc = int(round((b - a) / h))
        if n_calc < 1:
            n_calc = 1
        return a, b, h, n_calc

    raise ValueError("Debe especificarse h o n.")


def construir_malla_t(a: float, b: float, h: float = None, n: int = None):
    """
    Construye el arreglo de nodos t_0, ..., t_N cubriendo exactamente [a, b].
    Si h no divide exactamente a (b - a), recorta el último paso para aterrizar en b.
    """
    if n is not None:
        a_v, b_v, h_v, n_v = validar_pvi(a, b, n=n)
        t_vals = np.linspace(a_v, b_v, n_v + 1, dtype=float)
        return t_vals, h_v, n_v

    a_v, b_v, h_v, _ = validar_pvi(a, b, h=h)
    pasos_exactos = (b_v - a_v) / h_v
    n_redondeado = int(round(pasos_exactos))
    if n_redondeado >= 1 and abs(pasos_exactos - n_redondeado) <= 1e-9:
        t_vals = np.linspace(a_v, b_v, n_redondeado + 1, dtype=float)
        return t_vals, h_v, n_redondeado

    nodos = [a_v]
    t_act = a_v
    while t_act + h_v < b_v - 1e-12 * max(1.0, abs(b_v)):
        t_act = t_act + h_v
        nodos.append(t_act)
    nodos.append(b_v)
    t_vals = np.asarray(nodos, dtype=float)
    return t_vals, h_v, len(t_vals) - 1


def expr_edo_a_html(expr, lhs: str = "y'") -> str:
    """Convierte una expresión de SymPy a HTML legible para títulos en Plotly."""
    texto = sp.latex(expr)
    texto = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", texto)
    texto = re.sub(r"\^([a-zA-Z0-9])", r"<sup>\1</sup>", texto)
    texto = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", texto)
    texto = re.sub(r"_([a-zA-Z0-9])", r"<sub>\1</sub>", texto)
    texto = texto.replace(r"\cdot", "·").replace(r"\left(", "(").replace(r"\right)", ")")
    texto = texto.replace("\\", "")
    return f"<i>{lhs} = {texto}</i>"


def parsear_solucion_exacta(texto: str):
    """
    Convierte una solución analítica opcional y(t) en función NumPy y expresión SymPy.
    Variable permitida: 't'.
    """
    if not texto or not texto.strip():
        return None, None

    sym_t = sp.Symbol("t")
    expr = _parsear_expresion_sympy(texto, {"t": sym_t})

    extras = expr.free_symbols - {sym_t}
    if extras:
        nombres = ", ".join(sorted(str(s) for s in extras))
        raise ValueError(
            f"Variables no reconocidas en la solución exacta: {nombres}. Usa únicamente 't'."
        )

    func_raw = sp.lambdify(sym_t, expr, modules="numpy")

    def y_exacta(t_val):
        res = func_raw(t_val)
        if np.ndim(t_val) == 0:
            return float(res)
        arr = np.asarray(res, dtype=float)
        if arr.ndim == 0:
            return np.full_like(np.asarray(t_val, dtype=float), float(arr), dtype=float)
        return arr

    return y_exacta, expr


def solucion_referencia_rk4(f, a: float, b: float, y0: float, n_pasos: int = 800):
    """
    Calcula una solución de referencia de alta precisión en [a, b] mediante RK4 fino
    (sin depender de scipy). Retorna (t_ref, y_ref) o (None, None) si diverge.
    """
    a, b, y0 = float(a), float(b), float(y0)
    n_pasos = max(int(n_pasos), 100)
    h = (b - a) / n_pasos

    t_ref = np.linspace(a, b, n_pasos + 1)
    y_ref = np.empty(n_pasos + 1, dtype=float)
    y_ref[0] = y0

    w = y0
    for i in range(n_pasos):
        ti = t_ref[i]
        try:
            k1 = h * float(f(ti, w))
            k2 = h * float(f(ti + 0.5 * h, w + 0.5 * k1))
            k3 = h * float(f(ti + 0.5 * h, w + 0.5 * k2))
            k4 = h * float(f(ti + h, w + k3))
            w = w + (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        except Exception:
            return None, None
        if not np.isfinite(w) or abs(w) > 1e12:
            return None, None
        y_ref[i + 1] = w

    return t_ref, y_ref


def cargar_doc_edo(nombre_archivo: str) -> str:
    """Lee el apunte Markdown correspondiente dentro de edos/docs/."""
    ruta = os.path.join(os.path.dirname(os.path.dirname(__file__)), "docs", nombre_archivo)
    with open(ruta, "r", encoding="utf-8") as archivo:
        return archivo.read()

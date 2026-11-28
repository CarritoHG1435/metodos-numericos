import math
import numpy as np
import sympy as sp
import pandas as pd


class ExistenciaPuntoFijoException(Exception):
    def __init__(self, ran_min, ran_max, a, b):
        self.dom = (a, b)
        self.ran = (ran_min, ran_max)
        mensaje = (
            f"No se puede garantizar la existencia de un punto fijo ya que "
            f"[{ran_min:.6g}, {ran_max:.6g}] ⊄ [{a:.6g}, {b:.6g}]"
        )
        super().__init__(mensaje)


class UnicidadNoGarantizadaException(Exception):
    def __init__(self, k):
        self.k = k
        mensaje = f"No se puede garantizar la unicidad del punto fijo ya que |g'(x)| ≤ {k:.6g} ≮ 1"
        super().__init__(mensaje)


def _evaluar_real(func, val):
    res = func(val)
    if isinstance(res, (complex, np.complexfloating)):
        if abs(res.imag) > 1e-12:
            raise ValueError(f"La función devolvió un valor complejo ({res}) en x = {val}.")
        res = res.real
    res_f = float(res)
    if not math.isfinite(res_f):
        raise ValueError(f"La función produjo un valor no finito ({res_f}) en x = {val}.")
    return res_f


def _verificar_existencia_y_unicidad(g, a, b, gxpr=None):
    x = sp.Symbol("x", real=True)
    dom = sp.Interval(a, b)

    # Intentar primero obtener expresión simbólica para análisis exacto
    expr_g = gxpr
    if expr_g is None:
        try:
            expr_g = g(x)
        except Exception:
            expr_g = None

    if expr_g is not None:
        try:
            ran = sp.calculus.util.function_range(expr_g, x, dom)
            if isinstance(ran, sp.Interval) and ran.start.is_real and ran.end.is_real:
                ran_min, ran_max = float(ran.start), float(ran.end)
                holgura = 1e-9 * max(1.0, abs(a), abs(b))
                if ran_min < a - holgura or ran_max > b + holgura:
                    raise ExistenciaPuntoFijoException(ran_min, ran_max, a, b)

                dg = sp.diff(expr_g, x)
                k_val = sp.maximum(sp.Abs(dg), x, dom)
                if k_val.is_real:
                    k = float(k_val)
                    if k >= 1.0 - 1e-12:
                        raise UnicidadNoGarantizadaException(k)
                    return k
        except (ExistenciaPuntoFijoException, UnicidadNoGarantizadaException):
            raise
        except Exception:
            pass

    # Respaldo numérico denso (ej. funciones con numpy ufuncs o expresiones complejas para SymPy)
    xs = np.linspace(a, b, 2001)
    gs = np.array([_evaluar_real(g, float(xi)) for xi in xs], dtype=float)
    g_min, g_max = float(gs.min()), float(gs.max())
    holgura = 1e-9 * max(1.0, abs(a), abs(b))
    if g_min < a - holgura or g_max > b + holgura:
        raise ExistenciaPuntoFijoException(g_min, g_max, a, b)

    k = float(np.max(np.abs(np.diff(gs) / np.diff(xs))))
    if k >= 1.0 - 1e-9:
        raise UnicidadNoGarantizadaException(k)
    return k


def punto_fijo(f, g, a, b, p0, err=1e-6, it=100, expr=None, gxpr=None):
    """
    Encuentra un punto fijo p de g(x) = x en [a, b] (equivalente a una raíz de f(x) = 0).
    Retorna (df, resul).
    """
    a, b, p0 = float(a), float(b), float(p0)
    if err <= 0:
        raise ValueError("La tolerancia debe ser mayor que cero.")
    if int(it) < 1:
        raise ValueError("El número máximo de iteraciones debe ser al menos 1.")
    if a >= b:
        raise ValueError("El intervalo debe cumplir a < b.")
    if not (a <= p0 <= b):
        raise ValueError("El punto inicial p0 debe pertenecer al intervalo [a, b].")

    _verificar_existencia_y_unicidad(g, a, b, gxpr=gxpr)

    pi = [p0]
    gpi = [_evaluar_real(g, p0)]
    err_a = [abs(gpi[-1] - pi[-1])]

    i = 1
    while i < int(it) and err_a[-1] > err:
        siguiente_p = gpi[-1]
        siguiente_gp = _evaluar_real(g, siguiente_p)
        pi.append(siguiente_p)
        gpi.append(siguiente_gp)
        err_a.append(abs(siguiente_gp - siguiente_p))
        i += 1

    resul = gpi[-1]

    # Verificar que el punto fijo encontrado realmente corresponde a una raíz de f(x) = 0
    f_res = _evaluar_real(f, resul)
    if abs(f_res) > max(1e-3, err * 1000):
        raise ValueError(
            f"Función g(x) no es válida para f(x) = 0: en el punto fijo p = {resul:.6f}, "
            f"f(p) = {f_res:.6g} ≠ 0."
        )

    df = pd.DataFrame({
        "pi": pi,
        "g(pi)": gpi,
        "absErr": err_a,
    })
    return df, resul

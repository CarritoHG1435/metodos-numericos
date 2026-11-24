import math
import sympy as sp
import pandas as pd
from raices.metodos.metodo_newtonRaphson import newton_raphson

class ExistenciaPuntoFijoException(Exception):
    def __init__(self, dom, ran):
        self.dom = dom
        self.ran = ran
        mensaje = f'No se puede garantizar la existencia de un punto fijo ya que [{ran.start}, {ran.end}] ⊄ [{dom.start}, {dom.end}]'
        super().__init__(mensaje)

class UnicidadNoGarantizadaException(Exception):
    def __init__(self, k):
        self.k = k
        mensaje = f'No se puede garantizar la unicidad del punto fijo ya que |g\'(x)|≤ {k} ≮ 1 '
        super().__init__(mensaje)


def punto_fijo(f,g, a,b,p0,err = 0.000001,it = 100):
    x = sp.Symbol('x')
    df = sp.lambdify(x, sp.diff(f(x)), 'numpy')
    _, sol = newton_raphson(f, df,p0, err)
    if not math.isclose(g(sol), sol):
        raise Exception('Funcion g(x) no es valida')
    dom = sp.Interval(a,b)
    ran = sp.calculus.util.function_range(g(x),x,dom)
    if not ran.is_subset(dom):
        raise ExistenciaPuntoFijoException(dom,ran)
    dg = sp.diff(g(x))
    k = abs(float(sp.maximum(dg, x , dom)))
    if k > 1:
        raise UnicidadNoGarantizadaException(k)
    pi = [p0]
    gpi = [g(p0)]
    err_a = [abs(gpi[-1] - pi[-1])]
    i = 1
    while i < it and err_a[-1] > err:
        pi.append(gpi[-1])
        gpi.append(g(pi[-1]))
        err_a.append(abs(gpi[-1] - pi[-1]))
    resul = gpi[-1]
    df = pd.DataFrame({
        'pi': pi,
        'g(pi)': gpi,
        'absErr': err_a
    })
    return df, resul
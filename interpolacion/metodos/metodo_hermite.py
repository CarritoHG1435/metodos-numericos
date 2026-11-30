import numpy as np
import sympy as sp

try:
    from interpolacion.metodos.metodo_lagrange import pol_lagrange as L
except ImportError:
    from metodo_lagrange import pol_lagrange as L


def Hc(n, j, X):
    x = sp.symbols('x')
    return (x - X[j]) * (L(X, n, j) ** 2)


def H(n, j, X):
    x = sp.symbols('x')
    Lagr = L(X, n, j)
    dL = sp.diff(Lagr).subs(x, X[j])
    L2 = Lagr ** 2
    return (1 - 2 * (x - X[j]) * dL) * L2


def hermite_puntos(X, Y, dY):
    """Construye el polinomio de Hermite a partir de nodos (X, Y, dY)."""
    if not (len(X) == len(Y) == len(dY)):
        raise ValueError("Las longitudes de X, Y y dY deben coincidir.")
    if len(X) == 0:
        raise ValueError("Se requiere al menos un punto.")
    if len(set(X)) != len(X):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    n = len(X)
    prim = np.sum([Y[j] * H(n, j, X) for j in range(n)])
    seg = np.sum([dY[j] * Hc(n, j, X) for j in range(n)])
    return sp.simplify(prim + seg)


def Hermite(f, X):
    x = sp.symbols('x')
    df = sp.diff(f(x))
    dfx = sp.lambdify(x, df)
    n = len(X)
    prim = np.sum([f(X[j]) * H(n, j, X) for j in range(n)])
    seg = np.sum([dfx(X[j]) * Hc(n, j, X) for j in range(n)])
    return sp.simplify(prim + seg)


if __name__ == '__main__':
    f = lambda x: (2 * x**3 + 15 * sp.cos(8 - 5 * x)) / (sp.exp(2 * x - 8) + 7)
    X = [1.5, 1.8, 2.1, 2.4, 2.7, 3.0, 3.3, 3.6, 4.2]
    pol = Hermite(f, X)
    print(pol)

import numpy as np
import sympy as sp


def tabla_frac_div(X, Y):
    """Construye la tabla triangular inferior de diferencias divididas de Newton."""
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    if len(X) != len(Y):
        raise Exception('No coinciden las longitudes de los arreglos')
    if len(X) == 0:
        raise ValueError('Se requiere al menos un punto.')
    if len(np.unique(X)) != len(X):
        raise ValueError('Los valores de x deben ser distintos entre sí.')

    n = len(X)
    matr = np.zeros((n, n), dtype=float)
    matr[:, 0] = Y
    for j in range(1, n):
        matr[j:, j] = (matr[j:, j - 1] - matr[j - 1:-1, j - 1]) / (X[j:] - X[:-j])
    return matr


def frac_div(X, Y):
    """Construye el polinomio interpolante en forma de diferencias divididas de Newton."""
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    matr = tabla_frac_div(X, Y)

    pol = sp.Float(matr[0, 0]) if len(X) > 1 else sp.sympify(Y[0])
    x = sp.Symbol('x')
    for k in range(1, len(X)):
        factor = 1
        for j in range(k):
            factor *= (x - X[j])
        pol += matr[k, k] * factor
    return pol

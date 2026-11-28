import numpy as np
import sympy as sp

def frac_div(X, Y):
    if len(X) != len(Y):
        raise Exception('No coinciden las longitudes de los arreglos')
    matr = np.zeros((len(X), len(Y)))
    n = len(X)
    matr[:,0] = Y
    for j in range(1, n):
        arr = np.zeros(len(X), dtype=float)
        arr[j:] = (matr[j:, j - 1] - matr[j - 1: -1, j - 1]) / (X[j:] - X[:-j])
        matr[:, j] = arr
    pol = Y[0]
    x = sp.symbols('x')
    for k in range(1, len(X)):
        pol +=  matr[k][k] * np.prod([x - X[j] for j in range(k-1)])
    return pol
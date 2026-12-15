import numpy as np
import sympy as sp

def pol_lagrange(X, n, i):
    x = sp.Symbol('x')
    num = np.prod([x - X[j] for j in range(n) if i != j])
    den = np.prod([X[i] - X[j] for j in range(n) if i != j])
    return num / den

def lagrange(X, Y):
    if len(X) != len(Y):
        raise Exception('Cantidad dispareja de puntos')
    n = len(X)
    pol = 0
    for i, y in enumerate(Y):
        pol += y * pol_lagrange(X, n, i)
    return sp.simplify(pol)

if __name__ ==  '__main__':
    X = [-1,1,2,3]
    Y = [3,-2,4,2]
    pol = lagrange(X,Y)
    print(pol)
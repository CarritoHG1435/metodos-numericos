import numpy as np
import sympy as sp


def matriz_neville(x, y):
    """Construye la matriz simbólica triangular inferior de Neville para los puntos (x, y)."""
    if len(x) != len(y):
        raise ValueError("No coinciden las longitudes de x e y.")
    if len(x) == 0:
        raise ValueError("Se requiere al menos un punto.")
    if len(set(x)) != len(x):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    t = sp.Symbol('x')
    n = len(x)
    matrix_nev = np.full((n, n), 0 * t, dtype=object)
    for i in range(n):
        matrix_nev[i][0] = sp.sympify(y[i])

    for j in range(1, n):
        for i in range(j, n):
            resul = ((t - x[i - j]) * matrix_nev[i][j - 1] - (t - x[i]) * matrix_nev[i - 1][j - 1]) / (x[i] - x[i - j])
            matrix_nev[i][j] = resul

    return matrix_nev


def neville(x, y, x_val=None):
    """
    Obtiene el polinomio interpolante mediante el método de Neville.
    Si se proporciona `x_val`, retorna (p_exp, p_eval, matrix_nev); en caso contrario retorna p_exp.
    """
    matrix_nev = matriz_neville(x, y)
    p_exp = sp.expand(matrix_nev[-1][-1])
    if x_val is not None:
        t = sp.Symbol('x')
        p_eval = float(sp.N(p_exp.subs(t, x_val)))
        return p_exp, p_eval, matrix_nev
    return p_exp


if __name__ == '__main__':
    import matplotlib.pyplot as plt

    def f(val):
        return (2 * val ** 3 + 15 * np.cos(8 - 5 * val)) / (np.e ** (2 * val - 8) + 7)

    x_pts = [1.5, 1.8, 2.1, 2.4]
    y_pts = [f(i) for i in x_pts]
    x_val = 1.3

    t = sp.Symbol('x')
    p_exp, y_val, matrix_nev = neville(x_pts, y_pts, x_val=x_val)
    p = sp.lambdify(t, p_exp)

    print("Polinomio expandido:", p_exp)
    print(f"Evaluación en x = {x_val}: {y_val}")
    print(matrix_nev)

    xl = np.linspace(-1, 3, 100)
    plt.plot(xl, f(xl), label='f(x)')
    plt.plot(xl, p(xl), label='p(x)')
    plt.scatter(x_pts, y_pts)
    plt.legend()
    plt.show()

import numpy as np


def rombert(metodo, f, a, b, n):
    a, b, n = float(a), float(b), int(n)
    if a >= b:
        raise ValueError("El límite inferior a debe ser estrictamente menor que el límite superior b.")
    if n < 1:
        raise ValueError("El nivel n debe ser al menos 1.")

    N = np.array([2 ** ni for ni in range(n)])
    mtx = np.zeros((n, n))
    mtx[:, 0] = [metodo(f, a, b, ni) for ni in N]
    for j in range(1, n):
        for i in range(j, n):
            mtx[i][j] = mtx[i][j - 1] + (mtx[i][j - 1] - mtx[i - 1][j - 1]) / (4 ** j - 1)
    return mtx[n - 1][n - 1], mtx


metodo = lambda f, a, b, n: 0.5 * (h := (b - a) / (n)) * (
    f(a) + 2 * np.sum([f(xi) for xi in np.linspace(a + h, b - h, int(n) - 1)]) + f(b)
)


if __name__ == "__main__":
    f = lambda x: np.exp(3 * x) * (np.sin(x + 2) ** 2)
    a = 2
    b = 7
    n = 10
    res, mtx = rombert(metodo, f, a, b, n)
    print(mtx)
    print(res)

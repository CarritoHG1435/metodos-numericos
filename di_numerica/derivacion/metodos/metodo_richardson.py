"""
Recibe la funcion de un metodo, el punto inicial, la h inicial y el grado hasta que se llegara el O(h^n)
"""
import numpy as np


METODOS_2_PUNTOS = {
    "progresiva": {
        "nombre": "2 puntos — Progresiva (hacia adelante)",
        "func": lambda f, xo, H: (f(xo + H) - f(xo)) / H,
        "formula_base_latex": r"M(h) = \frac{f(x_0 + h) - f(x_0)}{h}",
    },
    "regresiva": {
        "nombre": "2 puntos — Regresiva (hacia atrás)",
        "func": lambda f, xo, H: (f(xo) - f(xo - H)) / H,
        "formula_base_latex": r"M(h) = \frac{f(x_0) - f(x_0 - h)}{h}",
    },
}


def richardson(metodo, f, xo, h, n):
    h = float(h)
    xo = float(xo)
    n = int(n)
    if h <= 0 or not np.isfinite(h):
        raise ValueError("El tamaño de paso h debe ser estrictamente positivo y finito.")
    if n < 1:
        raise ValueError("El nivel n debe ser al menos 1.")

    mtx = np.zeros((n, n))
    H = np.array([h / (2 ** i) for i in range(n)])
    try:
        col0 = metodo(f, xo, H)
        mtx[:, 0] = col0["derivada"] if isinstance(col0, dict) else col0
    except TypeError:
        vals = [metodo(f, xo, float(hi)) for hi in H]
        mtx[:, 0] = [v["derivada"] if isinstance(v, dict) else float(v) for v in vals]

    if not np.all(np.isfinite(mtx[:, 0])):
        raise ValueError("La función produjo valores no finitos al evaluar los pasos h/2ⁱ.")

    for j in range(1, n):
        for i in range(j, n):
            mtx[i][j] = mtx[i][j - 1] + (mtx[i][j - 1] - mtx[i - 1][j - 1]) / (2 ** j - 1)
    return mtx[n - 1][n - 1], mtx


if __name__ == "__main__":
    f = lambda x: 3 * x * np.cos(x)
    metodo_2pts = METODOS_2_PUNTOS["progresiva"]["func"]
    aprox, mtx = richardson(metodo_2pts, f, xo=0.5, h=0.1, n=4)
    exacta = 3 * np.cos(0.5) - 3 * 0.5 * np.sin(0.5)
    print("Matriz de Richardson (2 puntos progresiva, 2^j - 1):")
    print(mtx)
    print(f"Aproximación final: {aprox:.9f} | Exacta: {exacta:.9f} | Error: {abs(exacta - aprox):.2e}")

import numpy as np
import pandas as pd


def splines(puntos, tipo="natural", dy0=0.0, dyn=0.0):
    puntos = np.array(puntos, dtype=float)
    if len(puntos) < 2:
        raise ValueError("Se requieren al menos 2 puntos para construir un spline cúbico.")

    puntos = puntos[np.argsort(puntos[:, 0])]
    px, py = puntos[:, 0], puntos[:, 1]
    if len(np.unique(px)) != len(px):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    arr_h = []
    for i in range(len(puntos) - 1):
        arr_h.append(puntos[i + 1][0] - puntos[i][0])

    mtx_A = np.zeros([len(puntos), len(puntos)])
    l = len(puntos) - 1
    vec_b = np.zeros(len(puntos))

    if tipo == "natural":
        mtx_A[0][0] = 1
        mtx_A[l][l] = 1
    elif tipo == "sujeto":
        mtx_A[0][0] = 2 * arr_h[0]
        mtx_A[0][1] = arr_h[0]
        vec_b[0] = (3 / arr_h[0]) * (puntos[1][1] - puntos[0][1]) - 3 * float(dy0)
        mtx_A[l][l - 1] = arr_h[l - 1]
        mtx_A[l][l] = 2 * arr_h[l - 1]
        vec_b[l] = 3 * float(dyn) - (3 / arr_h[l - 1]) * (puntos[l][1] - puntos[l - 1][1])
    else:
        raise ValueError("Tipo de frontera inválido. Usa 'natural' o 'sujeto'.")

    for i in range(1, l):
        mtx_A[i][i] = 2 * (arr_h[i - 1] + arr_h[i])
        mtx_A[i][i - 1] = arr_h[i - 1]
        mtx_A[i][i + 1] = arr_h[i]
        vec_b[i] = ((3 / arr_h[i]) * (puntos[i + 1][1] - puntos[i][1])) - ((3 / arr_h[i - 1]) * (puntos[i][1] - puntos[i - 1][1]))

    arr_c = np.linalg.solve(mtx_A, vec_b)

    arr_d = []
    arr_b = []

    for j in range(l):
        arr_d.append((arr_c[j + 1] - arr_c[j]) / (3 * arr_h[j]))
        arr_b.append(((puntos[j + 1][1] - puntos[j][1]) / arr_h[j]) - ((arr_h[j] / 3) * (2 * arr_c[j] + arr_c[j + 1])))

    data = {
        "x": px,
        "a": py,
        "b": [*arr_b, 'N/A'],
        "c": arr_c,
        "d": [*arr_d, 'N/A'],
    }
    df = pd.DataFrame(data)
    return df


if __name__ == "__main__":
    import matplotlib.pyplot as plt

    puntos = np.array([(1, -2), (1.5, 1), (2.4, 4), (3.2, 2), (4, -1), (4.5, 3), (6, 5), (6.7, 2)])
    df = splines(puntos)
    px, py = df["x"].to_numpy(), df["a"].to_numpy()
    arr_b, arr_c, arr_d = df["b"].tolist()[:-1], df["c"].to_numpy(), df["d"].tolist()[:-1]
    l = len(puntos) - 1

    for i in range(l):
        plt.scatter(px[i], py[i])
        x = np.linspace(px[i], px[i + 1], 100)
        x0 = px[i]
        Si = py[i] + arr_b[i] * (x - x0) + arr_c[i] * (x - x0) ** 2 + arr_d[i] * (x - x0) ** 3
        plt.plot(x, Si)
    plt.scatter(px[-1], py[-1])

    plt.savefig('spline.png')
    print(df)

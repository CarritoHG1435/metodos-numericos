import pandas as pd
import numpy as np


def biseccion(a, b, f, err, max_iter=100):
    if err <= 0:
        raise ValueError("La tolerancia debe ser mayor que cero.")
    if int(max_iter) < 1:
        raise ValueError("El número máximo de iteraciones debe ser al menos 1.")

    a, b = float(a), float(b)
    if a >= b:
        raise ValueError("El intervalo debe cumplir a < b.")

    fa, fb = float(f(a)), float(f(b))
    if fa == 0:
        df = pd.DataFrame({"a": np.array([a]), "b": np.array([b]), "c": np.array([a]), "err": np.array([0.0])})
        return (df, a)
    if fb == 0:
        df = pd.DataFrame({"a": np.array([a]), "b": np.array([b]), "c": np.array([b]), "err": np.array([0.0])})
        return (df, b)
    if fa * fb > 0:
        raise ValueError("Debe de haber diferencia de signos entre f(a) y f(b).")

    c0 = (a + b) / 2
    fc0 = float(f(c0))
    vec_a = [a]
    vec_b = [b]
    vec_c = [c0]
    err0 = 0.0 if fc0 == 0 else (abs((b - a) / b) if b != 0 else abs(b - a))
    vec_err = [err0]

    iteracion = 0
    while fc0 != 0 and vec_err[-1] > err and iteracion < int(max_iter):
        fa_act = float(f(vec_a[-1]))
        fc_act = float(f(vec_c[-1]))
        fb_act = float(f(vec_b[-1]))

        if fc_act == 0:
            vec_err[-1] = 0.0
            break
        if fa_act * fc_act < 0:
            vec_a.append(vec_a[-1])
            vec_b.append(vec_c[-1])
        elif fb_act * fc_act < 0:
            vec_a.append(vec_c[-1])
            vec_b.append(vec_b[-1])
        else:
            raise ValueError("Debe de haber diferencia de signos entre f(a) y f(b).")

        nuevo_c = (vec_a[-1] + vec_b[-1]) / 2
        vec_c.append(nuevo_c)

        if float(f(nuevo_c)) == 0:
            vec_err.append(0.0)
            break
        elif nuevo_c != 0:
            vec_err.append(abs((nuevo_c - vec_c[-2]) / nuevo_c))
        else:
            vec_err.append(abs(nuevo_c - vec_c[-2]))
        iteracion += 1

    data = {
        "a": np.array(vec_a),
        "b": np.array(vec_b),
        "c": np.array(vec_c),
        "err": np.array(vec_err),
    }

    df = pd.DataFrame(data)
    resul = float(vec_c[-1])

    return (df, resul)

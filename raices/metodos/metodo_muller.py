import cmath
import pandas as pd


def _normalizar_numero(valor):
    """Convierte complejos con parte imaginaria despreciable a float real."""
    if isinstance(valor, complex):
        if abs(valor.imag) <= 1e-15:
            return float(valor.real)
        return complex(valor)
    try:
        if abs(complex(valor).imag) <= 1e-15:
            return float(complex(valor).real)
        return complex(valor)
    except (TypeError, ValueError):
        return float(valor)


def muller(f, p0, p1, p2, err=1e-6, max_iter=100):
    """
    Encuentra una raíz (real o compleja) de f(x) = 0 usando el método de Müller
    a partir de tres aproximaciones iniciales p0, p1 y p2.
    """
    if err <= 0:
        raise ValueError("La tolerancia debe ser mayor que cero.")
    if max_iter < 1:
        raise ValueError("El número máximo de iteraciones debe ser al menos 1.")
    if p0 == p1 or p1 == p2 or p0 == p2:
        raise ValueError("Los tres puntos iniciales p0, p1 y p2 deben ser distintos entre sí.")

    vec_p0 = []
    vec_p1 = []
    vec_p2 = []
    vec_p3 = []
    vec_fp3 = []
    vec_err = []

    p0_act = _normalizar_numero(p0)
    p1_act = _normalizar_numero(p1)
    p2_act = _normalizar_numero(p2)

    for _ in range(int(max_iter)):
        h1 = p1_act - p0_act
        h2 = p2_act - p1_act

        if h1 == 0 or h2 == 0 or (h1 + h2) == 0:
            raise ValueError("Dos aproximaciones consecutivas coincidieron y anularon el denominador.")

        fp0 = _normalizar_numero(f(p0_act))
        fp1 = _normalizar_numero(f(p1_act))
        fp2 = _normalizar_numero(f(p2_act))

        delta1 = (fp1 - fp0) / h1
        delta2 = (fp2 - fp1) / h2
        d = (delta2 - delta1) / (h2 + h1)

        b = delta2 + h2 * d
        c = fp2

        discriminante = cmath.sqrt(b**2 - 4 * d * c)
        if abs(b + discriminante) > abs(b - discriminante):
            denominador = b + discriminante
        else:
            denominador = b - discriminante

        if denominador == 0:
            if abs(c) == 0:
                p3_act = p2_act
                h = 0.0
            else:
                raise ValueError("El denominador del método de Müller se anuló; intenta con otros puntos iniciales.")
        else:
            h = (-2 * c) / denominador
            p3_act = p2_act + h

        p3_norm = _normalizar_numero(p3_act)
        fp3_norm = _normalizar_numero(f(p3_norm))
        error_act = float(abs(h))

        vec_p0.append(p0_act)
        vec_p1.append(p1_act)
        vec_p2.append(p2_act)
        vec_p3.append(p3_norm)
        vec_fp3.append(fp3_norm)
        vec_err.append(error_act)

        if error_act <= err or abs(fp3_norm) == 0:
            break

        p0_act = p1_act
        p1_act = p2_act
        p2_act = p3_norm

    df = pd.DataFrame({
        "p0": vec_p0,
        "p1": vec_p1,
        "p2": vec_p2,
        "p3": vec_p3,
        "f(p3)": vec_fp3,
        "err": vec_err,
    })

    return df, vec_p3[-1]

import cmath
import sympy as sp
import pandas as pd

from raices.metodos.metodo_muller import muller, _normalizar_numero


def evaluar_polinomio(coefs_desc, x):
    """Evalúa un polinomio dado en orden descendente [a_n, ..., a_0] usando Horner."""
    val = coefs_desc[0]
    for coef in coefs_desc[1:]:
        val = val * x + coef
    return val


def horner_div_sintetica(coefs_desc, x0):
    """
    Divide P(x) = a_n x^n + ... + a_0 entre (x - x0) usando división sintética (Horner).
    Retorna (q_coefs_desc, residuo) donde residuo = P(x0).
    """
    if len(coefs_desc) < 2:
        raise ValueError("El polinomio debe tener al menos grado 1 para aplicar división sintética.")

    q_coefs = [_normalizar_numero(coefs_desc[0])]
    for coef in coefs_desc[1:-1]:
        q_coefs.append(_normalizar_numero(coef + q_coefs[-1] * x0))
    residuo = _normalizar_numero(coefs_desc[-1] + q_coefs[-1] * x0)
    return q_coefs, residuo


def formula_general(coefs_desc):
    """Resuelve ax^2 + bx + c = 0 con fórmula general y retorna las dos raíces."""
    if len(coefs_desc) != 3:
        raise ValueError("La fórmula general requiere un polinomio de grado 2.")
    a, b, c = coefs_desc
    if a == 0:
        raise ValueError("El coeficiente cuadrático no puede ser cero.")
    disc = cmath.sqrt(b**2 - 4 * a * c)
    r1 = _normalizar_numero((-b + disc) / (2 * a))
    r2 = _normalizar_numero((-b - disc) / (2 * a))
    return [r1, r2]


def extraer_coeficientes(expr_o_texto):
    """Extrae coeficientes descendentes [a_n, ..., a_0] de una expresión polinomial en x."""
    x = sp.Symbol("x")
    expr = sp.sympify(expr_o_texto) if isinstance(expr_o_texto, str) else expr_o_texto
    try:
        poli = sp.Poly(sp.expand(expr), x)
    except sp.PolynomialError as exc:
        raise ValueError("La función ingresada debe ser un polinomio en la variable x.") from exc

    coefs = []
    for c in poli.all_coeffs():
        val = complex(c.evalf())
        coefs.append(_normalizar_numero(val))

    if len(coefs) <= 1:
        raise ValueError("El polinomio debe ser de grado al menos 1.")
    return coefs, poli.as_expr()


def _formatear_numero_latex(c):
    c_norm = _normalizar_numero(c)
    if isinstance(c_norm, complex):
        re = round(c_norm.real, 4)
        im = round(c_norm.imag, 4)
        sig = "+" if im >= 0 else "-"
        return f"({re:g} {sig} {abs(im):g}i)"
    val = round(float(c_norm), 4)
    if val.is_integer():
        return str(int(val))
    return f"{val:g}"


def _formatear_polinomio_latex(coefs_desc):
    """Construye la representación LaTeX de un polinomio desde sus coeficientes descendentes."""
    grado = len(coefs_desc) - 1
    partes = []
    for idx, c in enumerate(coefs_desc):
        exp = grado - idx
        c_norm = _normalizar_numero(c)
        if abs(c_norm) < 1e-12:
            continue

        var = "" if exp == 0 else ("x" if exp == 1 else f"x^{{{exp}}}")

        if isinstance(c_norm, complex):
            coef_str = _formatear_numero_latex(c_norm)
            termino = f"{coef_str}{var}"
            partes.append(f"+ {termino}" if partes else termino)
        else:
            val = float(c_norm)
            signo = "-" if val < 0 else "+"
            mag = abs(val)
            if exp > 0 and abs(mag - 1.0) < 1e-9:
                coef_str = ""
            else:
                coef_str = _formatear_numero_latex(mag)
            termino = f"{coef_str}{var}"
            if not partes:
                partes.append(f"-{termino}" if val < 0 else termino)
            else:
                partes.append(f"{signo} {termino}")

    return " ".join(partes) if partes else "0"


def _muller_sobre_polinomio(coefs_desc, p0, p1, p2, err, max_iter):
    """Ejecuta Müller sobre un polinomio con respaldo de puntos iniciales si hay degeneración."""
    f_aux = lambda x: evaluar_polinomio(coefs_desc, x)
    candidatos = [
        (p0, p1, p2),
        (p0 + 0.37, p1 + 0.73, p2 + 1.13),
        (-1.5, 0.5, 2.5),
        (0.5 + 0.3j, 1.2 - 0.4j, -0.7 + 0.5j),
    ]
    ultimo_error = None
    for q0, q1, q2 in candidatos:
        try:
            return muller(f_aux, q0, q1, q2, err=err, max_iter=max_iter)
        except ValueError as exc:
            ultimo_error = exc
    raise ultimo_error


def deflacion_con_pasos(expr_o_coefs, p0=0.0, p1=1.0, p2=2.0, err=1e-6, max_iter=100):
    """
    Obtiene todas las raíces (reales y complejas) de un polinomio aplicando
    el método de Müller y deflación por división sintética (Horner), resolviendo
    el polinomio cuadrático final con la fórmula general.

    Retorna (df_raices, raices, pasos).
    """
    if isinstance(expr_o_coefs, (list, tuple)):
        coefs_orig = [_normalizar_numero(c) for c in expr_o_coefs]
        if len(coefs_orig) <= 1:
            raise ValueError("El polinomio debe ser de grado al menos 1.")
    else:
        coefs_orig, _ = extraer_coeficientes(expr_o_coefs)

    if err <= 0:
        raise ValueError("La tolerancia debe ser mayor que cero.")
    if int(max_iter) < 1:
        raise ValueError("El número máximo de iteraciones debe ser al menos 1.")

    aux = list(coefs_orig)
    raices = []
    registros = []
    pasos = []

    while len(aux) - 1 > 2:
        grado_act = len(aux) - 1
        df_muller, r = _muller_sobre_polinomio(aux, p0, p1, p2, err, int(max_iter))
        q_coefs, residuo = horner_div_sintetica(aux, r)

        val_orig = _normalizar_numero(evaluar_polinomio(coefs_orig, r))
        raices.append(r)
        registros.append({
            "Raíz #": len(raices),
            "Raíz (r)": r,
            "Grado P(x)": grado_act,
            "Método": "Müller",
            "Iteraciones": len(df_muller),
            "|P_orig(r)|": float(abs(val_orig)),
        })
        pasos.append({
            "paso": len(pasos) + 1,
            "grado": grado_act,
            "metodo": "Müller + Horner",
            "polinomio_latex": _formatear_polinomio_latex(aux),
            "cociente_latex": _formatear_polinomio_latex(q_coefs),
            "raices_paso": [r],
            "residuo": float(abs(residuo)),
            "df_muller": df_muller,
        })
        aux = q_coefs

    grado_rest = len(aux) - 1
    if grado_rest == 2:
        ultimas = formula_general(aux)
        poli_latex = _formatear_polinomio_latex(aux)
        for r in ultimas:
            val_orig = _normalizar_numero(evaluar_polinomio(coefs_orig, r))
            raices.append(r)
            registros.append({
                "Raíz #": len(raices),
                "Raíz (r)": r,
                "Grado P(x)": 2,
                "Método": "Fórmula general",
                "Iteraciones": 1,
                "|P_orig(r)|": float(abs(val_orig)),
            })
        pasos.append({
            "paso": len(pasos) + 1,
            "grado": 2,
            "metodo": "Fórmula general",
            "polinomio_latex": poli_latex,
            "cociente_latex": None,
            "raices_paso": ultimas,
            "residuo": 0.0,
            "df_muller": None,
        })
    elif grado_rest == 1:
        r = _normalizar_numero(-aux[1] / aux[0])
        val_orig = _normalizar_numero(evaluar_polinomio(coefs_orig, r))
        raices.append(r)
        registros.append({
            "Raíz #": len(raices),
            "Raíz (r)": r,
            "Grado P(x)": 1,
            "Método": "Despeje lineal",
            "Iteraciones": 1,
            "|P_orig(r)|": float(abs(val_orig)),
        })
        pasos.append({
            "paso": len(pasos) + 1,
            "grado": 1,
            "metodo": "Despeje lineal",
            "polinomio_latex": _formatear_polinomio_latex(aux),
            "cociente_latex": None,
            "raices_paso": [r],
            "residuo": 0.0,
            "df_muller": None,
        })

    df_raices = pd.DataFrame(registros)
    return df_raices, raices, pasos


def deflacion(expr_o_coefs, p0=0.0, p1=1.0, p2=2.0, err=1e-6, max_iter=100):
    """Versión estándar consistente con los demás métodos: retorna (df_raices, raices)."""
    df_raices, raices, _ = deflacion_con_pasos(expr_o_coefs, p0=p0, p1=p1, p2=p2, err=err, max_iter=max_iter)
    return df_raices, raices

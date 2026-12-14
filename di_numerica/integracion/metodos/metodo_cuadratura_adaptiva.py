from dataclasses import dataclass, field
from typing import Optional
import numpy as np
import pandas as pd


@dataclass
class NodoCuadratura:
    """Nodo del árbol binario de cuadratura adaptativa de Simpson 1/3."""
    id: int
    parent_id: Optional[int]
    lado: str
    profundidad: int
    a: float
    b: float
    error_deseado: float
    error_actual: float
    s_ab: float
    aproximacion: float
    integral_final: float = 0.0
    aceptado: bool = False
    es_hoja: bool = True
    limite_profundidad: bool = False
    izq: Optional["NodoCuadratura"] = field(default=None, repr=False)
    der: Optional["NodoCuadratura"] = field(default=None, repr=False)


def _simpson13_tramo(fa, fm, fb, a, b):
    return ((b - a) / 6.0) * (fa + 4.0 * fm + fb)


def cuadratura_adaptiva(f, a, b, tol=1e-3, max_profundidad=12):
    """
    Aproxima la integral definida de f(x) en [a, b] mediante Cuadratura Adaptativa
    basada en Simpson 1/3 y construye el árbol completo de subdivisiones.
    """
    a, b, tol = float(a), float(b), float(tol)
    max_profundidad = int(max_profundidad)

    if a >= b:
        raise ValueError("El límite inferior a debe ser estrictamente menor que el límite superior b.")
    if tol <= 0 or not np.isfinite(tol):
        raise ValueError("La tolerancia deseada debe ser estrictamente positiva y finita.")
    if max_profundidad < 1:
        raise ValueError("La profundidad máxima debe ser al menos 1.")

    contador = {"id": 0, "evals": 0}
    nodos = []
    hojas = []

    def _eval(x_val):
        val = float(f(x_val))
        if not np.isfinite(val):
            raise ValueError(f"La función produjo un valor no finito en x = {x_val:.6g}.")
        contador["evals"] += 1
        return val

    def _recursivo(x_a, x_b, fa, fm, fb, s_ab, tol_nodo, profundidad, parent_id, lado):
        m = 0.5 * (x_a + x_b)
        m1 = 0.5 * (x_a + m)
        m2 = 0.5 * (m + x_b)

        fm1 = _eval(m1)
        fm2 = _eval(m2)

        s_izq = _simpson13_tramo(fa, fm1, fm, x_a, m)
        s_der = _simpson13_tramo(fm, fm2, fb, m, x_b)
        aprox_local = s_izq + s_der
        error_actual = abs(aprox_local - s_ab) / 15.0

        cumple_tol = error_actual <= tol_nodo
        alcanzo_limite = (not cumple_tol) and (profundidad >= max_profundidad)
        es_hoja = cumple_tol or alcanzo_limite

        nodo_id = contador["id"]
        contador["id"] += 1

        nodo = NodoCuadratura(
            id=nodo_id,
            parent_id=parent_id,
            lado=lado,
            profundidad=profundidad,
            a=x_a,
            b=x_b,
            error_deseado=tol_nodo,
            error_actual=error_actual,
            s_ab=s_ab,
            aproximacion=aprox_local,
            integral_final=aprox_local,
            aceptado=cumple_tol,
            es_hoja=es_hoja,
            limite_profundidad=alcanzo_limite,
        )
        nodos.append(nodo)

        if es_hoja:
            hojas.append(nodo)
            return nodo

        nodo.izq = _recursivo(x_a, m, fa, fm1, fm, s_izq, tol_nodo / 2.0, profundidad + 1, nodo_id, "Izquierdo")
        nodo.der = _recursivo(m, x_b, fm, fm2, fb, s_der, tol_nodo / 2.0, profundidad + 1, nodo_id, "Derecho")
        nodo.integral_final = nodo.izq.integral_final + nodo.der.integral_final
        return nodo

    m_ini = 0.5 * (a + b)
    fa_ini = _eval(a)
    fm_ini = _eval(m_ini)
    fb_ini = _eval(b)
    s_ini = _simpson13_tramo(fa_ini, fm_ini, fb_ini, a, b)

    raiz = _recursivo(a, b, fa_ini, fm_ini, fb_ini, s_ini, tol, 0, None, "Raíz")

    filas_nodos = []
    for nd in nodos:
        if nd.aceptado:
            estado = "Aceptado (hoja)"
        elif nd.limite_profundidad:
            estado = "Límite de profundidad"
        else:
            estado = "Subdividido"
        filas_nodos.append({
            "ID": nd.id,
            "Padre": "—" if nd.parent_id is None else str(nd.parent_id),
            "Nivel": nd.profundidad,
            "Rama": nd.lado,
            "Inicio (a)": nd.a,
            "Fin (b)": nd.b,
            "Error deseado": nd.error_deseado,
            "Error actual": nd.error_actual,
            "Aprox. integral": nd.aproximacion,
            "Estado": estado,
        })

    filas_hojas = [
        {
            "ID": nd.id,
            "Nivel": nd.profundidad,
            "Inicio (a)": nd.a,
            "Fin (b)": nd.b,
            "Ancho (b - a)": nd.b - nd.a,
            "Error deseado": nd.error_deseado,
            "Error actual": nd.error_actual,
            "Aprox. integral": nd.aproximacion,
            "Estado": "Aceptado" if nd.aceptado else "Límite prof.",
        }
        for nd in hojas
    ]

    prof_max_alc = max(nd.profundidad for nd in nodos)

    return {
        "integral": float(raiz.integral_final),
        "a": a,
        "b": b,
        "tol": tol,
        "raiz": raiz,
        "nodos": nodos,
        "hojas": hojas,
        "df_nodos": pd.DataFrame(filas_nodos),
        "df_hojas": pd.DataFrame(filas_hojas),
        "profundidad_max_alcanzada": prof_max_alc,
        "evaluaciones": contador["evals"],
    }


if __name__ == "__main__":
    f = lambda x: np.exp(-4.0 * (x - 0.5) ** 2)
    res = cuadratura_adaptiva(f, 0.0, 3.0, tol=1e-3, max_profundidad=10)
    print(f"Integral aproximada: {res['integral']:.8f}")
    print(f"Nodos totales: {len(res['nodos'])} | Hojas: {len(res['hojas'])} | Evaluaciones: {res['evaluaciones']}")
    print(res["df_nodos"])

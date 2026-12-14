import math
import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
import sympy as sp

from edos.metodos.graficas_edos import crear_figura_edo
from edos.metodos.metodo_taylor import resolver_taylor
from edos.metodos.util_edos import (
    cargar_doc_edo,
    parsear_edo_1er_orden,
    parsear_solucion_exacta,
    solucion_referencia_rk4,
)


def _simbolo_derivada_latex(k: int) -> str:
    if k == 0:
        return "f(t, y)"
    if k == 1:
        return "f'(t, y)"
    if k == 2:
        return "f''(t, y)"
    if k == 3:
        return "f'''(t, y)"
    return rf"f^{{({k})}}(t, y)"


def _formula_operador_T_latex(orden: int) -> str:
    terminos = ["f(t_i, w_i)"]
    for k in range(1, orden):
        fact = math.factorial(k + 1)
        pot_h = "h" if k == 1 else f"h^{{{k}}}"
        if k == 1:
            sym_d = "f'(t_i, w_i)"
        elif k == 2:
            sym_d = "f''(t_i, w_i)"
        elif k == 3:
            sym_d = "f'''(t_i, w_i)"
        else:
            sym_d = rf"f^{{({k})}}(t_i, w_i)"
        terminos.append(rf"\frac{{{pot_h}}}{{{fact}}}\,{sym_d}")
    return " + ".join(terminos)


def _construir_df_taylor(res, y_comp=None, etiqueta_comp="y(tᵢ) exacta"):
    """Formatea la tabla paso a paso de Taylor para Streamlit."""
    col_T = res["col_T"]
    col_inc = res["col_inc"]
    cols_d = res["columnas_derivadas"]

    filas = []
    for idx, fila in enumerate(res["tabla"]):
        registro = {
            "i": fila["i"],
            "tᵢ": f"{fila['t_i']:.6g}",
            "wᵢ": f"{fila['w_i']:.6f}",
        }
        for c_d in cols_d:
            val = fila[c_d]
            registro[c_d] = f"{val:.6f}" if np.isfinite(val) else "—"
        registro[col_T] = f"{fila[col_T]:.6f}" if np.isfinite(fila[col_T]) else "—"
        registro[col_inc] = f"{fila[col_inc]:.6f}" if np.isfinite(fila[col_inc]) else "—"
        registro["wᵢ₊₁"] = f"{fila['w_{i+1}']:.6f}" if np.isfinite(fila["w_{i+1}"]) else "—"

        if y_comp is not None and np.isfinite(y_comp[idx]):
            err = abs(float(y_comp[idx]) - fila["w_i"])
            registro[etiqueta_comp] = f"{float(y_comp[idx]):.6f}"
            registro["Error absoluto"] = f"{err:.2e}" if err > 0 else "0"
        filas.append(registro)
    return pd.DataFrame(filas)


st.title("📐 EDOs — Método de Taylor de Orden n")
st.markdown(
    "Aproxima el Problema de Valor Inicial $y' = f(t, y)$, $y(a) = \\alpha_0$ conservando el desarrollo "
    "de Taylor hasta orden $O(h^n)$ mediante derivadas totales simbólicas $f^{(k)}(t, y)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_edo("taylor.md"))

modo_particion = st.radio(
    "Definir la malla del intervalo [a, b] por:",
    ["Número de subintervalos (n)", "Tamaño de paso (h)"],
    horizontal=True,
)

valido = False
error_msg = None
res = None
expr = None
fig = None
df_tabla = None
y_comp_nodos = None
etiqueta_comp = None
es_exacta = False

with st.form("form_taylor"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Ecuación diferencial y' = f(t, y)",
        value="y - t**2 + 1",
        help="Usa sintaxis Python/SymPy con variables 't' y 'y'. Ejemplos: y - t**2 + 1, -5*y + 3*t*y, t + y",
    )

    col1, col2, col3, col4, col5 = st.columns(5)
    with col1:
        a = st.number_input("Inicio (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Fin (b)", value=2.0, format="%.6g")
    with col3:
        y0 = st.number_input("Condición inicial y(a)", value=0.5, format="%.6g")
    with col4:
        orden = int(st.number_input("Orden de Taylor", value=2, min_value=1, max_value=6, step=1))
    with col5:
        if modo_particion == "Número de subintervalos (n)":
            n_input = int(st.number_input("Subintervalos (N)", value=4, min_value=1, max_value=500, step=1))
            h_input = None
        else:
            h_input = st.number_input("Tamaño de paso (h)", value=0.5, min_value=1e-5, format="%.6g")
            n_input = None

    sol_exacta_str = st.text_input(
        "Solución analítica exacta y(t) (opcional, para calcular error exacto)",
        value="",
        placeholder="Ej: (t + 1)**2 - 0.5*exp(t)  ó  2*exp(-5*t + 1.5*t**2)",
        help="Déjalo vacío para comparar automáticamente con una curva de referencia RK4 fina.",
    )

    c_opt1, c_opt2 = st.columns(2)
    with c_opt1:
        mostrar_campo = st.checkbox("Mostrar campo de direcciones normalizado", value=True)
    with c_opt2:
        mostrar_ref = st.checkbox("Mostrar curva exacta / referencia", value=True)

    calcular = st.form_submit_button("🚀 Calcular (Taylor)", use_container_width=True)

    if calcular:
        try:
            f, expr = parsear_edo_1er_orden(funcion_str)
            res = resolver_taylor(expr, a, b, y0, orden=orden, h=h_input, n=n_input)

            t_ref, y_ref = None, None
            y_ex_fn, _ = parsear_solucion_exacta(sol_exacta_str)
            if y_ex_fn is not None:
                es_exacta = True
                etiqueta_comp = "y(tᵢ) exacta"
                t_dense = np.linspace(float(a), float(b), 400)
                y_dense = y_ex_fn(t_dense)
                y_comp_nodos = y_ex_fn(res["t"])
                if not np.all(np.isfinite(y_comp_nodos)):
                    raise ValueError("La solución exacta proporcionada produjo valores no finitos en [a, b].")
                if mostrar_ref:
                    t_ref, y_ref = t_dense, y_dense
            else:
                etiqueta_comp = "y(tᵢ) ref. (RK4)"
                t_rk4, y_rk4 = solucion_referencia_rk4(
                    f, a, b, y0, n_pasos=max(800, 10 * res["n"])
                )
                if t_rk4 is not None and y_rk4 is not None:
                    y_comp_nodos = np.interp(res["t"], t_rk4, y_rk4)
                    if mostrar_ref:
                        t_ref, y_ref = t_rk4, y_rk4

            traza_inicial = go.Scatter(
                x=[float(res["t"][0])],
                y=[float(res["w"][0])],
                mode="markers",
                name="Condición inicial (a, y₀)",
                marker=dict(color="#FFD166", size=12, symbol="diamond", line=dict(color="white", width=1.2)),
                hovertemplate="Inicio<br>t₀: %{x:.6g}<br>w₀: %{y:.6g}<extra></extra>",
            )

            fig = crear_figura_edo(
                res["t"],
                res["w"],
                f=f,
                expr=expr,
                nombre_metodo=f"Taylor orden {res['orden']} (h = {res['h']:.6g})",
                t_ref=t_ref,
                y_ref=y_ref,
                mostrar_campo=mostrar_campo,
                trazas_extra=[traza_inicial],
            )
            df_tabla = _construir_df_taylor(res, y_comp=y_comp_nodos, etiqueta_comp=etiqueta_comp)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Aproximación final w_{res['n']}", f"{res['w'][-1]:.6f}")
        c2.metric("Paso h · Orden", f"{res['h']:.6g}  (O(h^{res['orden']}))")

        if y_comp_nodos is not None and np.isfinite(y_comp_nodos[-1]):
            err_final = abs(float(y_comp_nodos[-1]) - float(res["w"][-1]))
            err_max = float(np.max(np.abs(y_comp_nodos - res["w"])))
            c3.metric("y(b) exacta" if es_exacta else "y(b) ref. (RK4)", f"{float(y_comp_nodos[-1]):.6f}")
            c4.metric("Error absoluto en b", f"{err_final:.2e}", delta=f"Máx: {err_max:.2e}", delta_color="off")
        else:
            c3.metric("Pasos ejecutados", f"{res['n']}")
            c4.metric("Orden del método", f"O(h^{res['orden']})")

        st.latex(
            rf"w_{{i+1}} = w_i + h\,T^{{({res['orden']})}}(t_i, w_i), \qquad "
            rf"T^{{({res['orden']})}}(t_i, w_i) = {_formula_operador_T_latex(res['orden'])}"
        )

        with st.expander(
            f"🧮 Derivadas totales simbólicas calculadas (f hasta orden {res['orden'] - 1})",
            expanded=(res["orden"] <= 4),
        ):
            for k, d_expr in enumerate(res["derivadas_expr"]):
                st.latex(rf"{_simbolo_derivada_latex(k)} = {sp.latex(d_expr)}")

        st.subheader("Tabla de iteraciones paso a paso")
        st.dataframe(df_tabla, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el Método de Taylor: {error_msg}")

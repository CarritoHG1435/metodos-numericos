import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from edos.metodos.graficas_edos import crear_figura_edo
from edos.metodos.metodo_adams_moulton import resolver_adams_moulton
from edos.metodos.util_edos import (
    cargar_doc_edo,
    parsear_edo_1er_orden,
    parsear_solucion_exacta,
    solucion_referencia_rk4,
)

FORMULAS_AM_LATEX = {
    2: (
        r"\text{Predictor (AB3): } w_{i+1}^{(p)} = w_i + \frac{h}{12}\bigl[23f_i - 16f_{i-1} + 5f_{i-2}\bigr], \qquad "
        r"\text{Corrector (AM2): } w_{i+1} = w_i + \frac{h}{12}\bigl[5f_{i+1}^{(p)} + 8f_i - f_{i-1}\bigr]"
    ),
    3: (
        r"\text{Predictor (AB4): } w_{i+1}^{(p)} = w_i + \frac{h}{24}\bigl[55f_i - 59f_{i-1} + 37f_{i-2} - 9f_{i-3}\bigr], \qquad "
        r"\text{Corrector (AM3): } w_{i+1} = w_i + \frac{h}{24}\bigl[9f_{i+1}^{(p)} + 19f_i - 5f_{i-1} + f_{i-2}\bigr]"
    ),
}


def _construir_df_am(res, y_comp=None, etiqueta_comp="y(tᵢ) exacta"):
    filas = []
    for idx, fila in enumerate(res["tabla"]):
        registro = {
            "i": fila["i"],
            "tᵢ": f"{fila['t_i']:.6g}",
            "Predictor wᵢ⁽ᵖ⁾": f"{fila['w_predicho']:.6f}" if np.isfinite(fila["w_predicho"]) else "—",
            "Corrector wᵢ": f"{fila['w_corregido']:.6f}",
            "f(tᵢ, wᵢ)": f"{fila['f(t_i, w_i)']:.6f}",
            "Origen": fila["origen"],
        }
        if y_comp is not None and np.isfinite(y_comp[idx]):
            err = abs(float(y_comp[idx]) - fila["w_corregido"])
            registro[etiqueta_comp] = f"{float(y_comp[idx]):.6f}"
            registro["Error absoluto"] = f"{err:.2e}" if err > 0 else "0"
        filas.append(registro)
    return pd.DataFrame(filas)


st.title("📐 EDOs — Método Multipaso de Adams-Moulton")
st.markdown(
    "Esquema implícito en modalidad **Predictor–Corrector (PECE)**: predice con Adams-Bashforth "
    "y corrige con Adams-Moulton de $2$ pasos ($O(h^3)$, AB3+AM2) o $3$ pasos ($O(h^4)$, AB4+AM3)."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_edo("adams_moulton.md"))

modo_particion = st.radio(
    "Definir la malla uniforme de [a, b] por:",
    ["Número de subintervalos (n)", "Tamaño de paso (h)"],
    horizontal=True,
)

valido = False
error_msg = None
res = None
fig = None
df_tabla = None
y_comp_nodos = None
es_exacta = False

with st.form("form_adams_moulton"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Ecuación diferencial y' = f(t, y)",
        value="y - t**2 + 1",
        help="Usa variables 't' y 'y'. Ejemplo: y - t**2 + 1",
    )
    col1, col2, col3, col4, col5 = st.columns(5)
    with col1:
        a = st.number_input("Inicio (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Fin (b)", value=2.0, format="%.6g")
    with col3:
        y0 = st.number_input("Condición inicial y(a)", value=0.5, format="%.6g")
    with col4:
        pasos_m = st.selectbox(
            "Pasos de Adams-Moulton",
            [2, 3],
            index=1,
            format_func=lambda m: f"{m} pasos (AB{m + 1}+AM{m}, O(h^{m + 1}))",
        )
    with col5:
        if modo_particion == "Número de subintervalos (n)":
            n_input = int(st.number_input("Subintervalos (n)", value=10, min_value=3, max_value=1000, step=1))
            h_input = None
        else:
            h_input = st.number_input("Tamaño de paso (h)", value=0.2, min_value=1e-5, format="%.6g")
            n_input = None

    sol_exacta_str = st.text_input(
        "Solución analítica exacta y(t) (opcional, para calcular error exacto)",
        value="",
        placeholder="Ej: (t + 1)**2 - 0.5*exp(t)",
        help="Déjalo vacío para comparar automáticamente con una curva de referencia RK4 fina.",
    )

    o1, o2 = st.columns(2)
    with o1:
        mostrar_campo = st.checkbox("Mostrar campo de direcciones normalizado", value=True)
    with o2:
        mostrar_ref = st.checkbox("Mostrar curva exacta / referencia", value=True)

    calcular = st.form_submit_button("🚀 Calcular (Adams-Moulton)", use_container_width=True)

    if calcular:
        try:
            f, expr = parsear_edo_1er_orden(funcion_str)
            res = resolver_adams_moulton(f, a, b, y0, pasos=pasos_m, h=h_input, n=n_input)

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
                t_rk4, y_rk4 = solucion_referencia_rk4(f, a, b, y0, n_pasos=max(800, 10 * res["n"]))
                if t_rk4 is not None and y_rk4 is not None:
                    y_comp_nodos = np.interp(res["t"], t_rk4, y_rk4)
                    if mostrar_ref:
                        t_ref, y_ref = t_rk4, y_rk4

            n_arr = res["pasos"] + 1
            trazas_extra = [
                go.Scatter(
                    x=res["t"][:n_arr],
                    y=res["w"][:n_arr],
                    mode="markers",
                    name=f"Arranque (Inicial + RK4, {n_arr} pts)",
                    marker=dict(color="#FFD166", size=11, symbol="diamond", line=dict(color="white", width=1.1)),
                    hovertemplate="Arranque<br>t: %{x:.6g}<br>w: %{y:.6g}<extra></extra>",
                )
            ]

            fig = crear_figura_edo(
                res["t"],
                res["w"],
                f=f,
                expr=expr,
                nombre_metodo=f"Adams-Moulton ({res['esquema']}, h = {res['h']:.6g})",
                t_ref=t_ref,
                y_ref=y_ref,
                mostrar_campo=mostrar_campo,
                trazas_extra=trazas_extra,
            )
            df_tabla = _construir_df_am(res, y_comp=y_comp_nodos, etiqueta_comp=etiqueta_comp)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Aproximación final w_{res['n']}", f"{res['w'][-1]:.6f}")
        c2.metric("Paso h · Esquema", f"{res['h']:.6g}  ({res['esquema']})")

        if y_comp_nodos is not None and np.isfinite(y_comp_nodos[-1]):
            err_final = abs(float(y_comp_nodos[-1]) - float(res["w"][-1]))
            err_max = float(np.max(np.abs(y_comp_nodos - res["w"])))
            c3.metric("y(b) exacta" if es_exacta else "y(b) ref. (RK4)", f"{float(y_comp_nodos[-1]):.6f}")
            c4.metric("Error absoluto en b", f"{err_final:.2e}", delta=f"Máx: {err_max:.2e}", delta_color="off")
        else:
            c3.metric("Orden global", f"O(h^{res['orden']})")
            c4.metric("Pasos totales", f"{res['n']}")

        st.latex(FORMULAS_AM_LATEX[res["pasos"]])

        st.subheader("Tabla Predictor–Corrector paso a paso")
        st.dataframe(df_tabla, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular Adams-Moulton: {error_msg}")

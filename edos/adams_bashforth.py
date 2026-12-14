import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from edos.metodos.graficas_edos import crear_figura_edo
from edos.metodos.metodo_adams_bashforth import resolver_adams_bashforth
from edos.metodos.util_edos import (
    cargar_doc_edo,
    parsear_edo_1er_orden,
    parsear_solucion_exacta,
    solucion_referencia_rk4,
)

FORMULAS_AB_LATEX = {
    2: r"w_{i+1} = w_i + \frac{h}{2}\bigl[3f_i - f_{i-1}\bigr] \qquad \bigl(\text{orden } O(h^2)\bigr)",
    3: r"w_{i+1} = w_i + \frac{h}{12}\bigl[23f_i - 16f_{i-1} + 5f_{i-2}\bigr] \qquad \bigl(\text{orden } O(h^3)\bigr)",
    4: r"w_{i+1} = w_i + \frac{h}{24}\bigl[55f_i - 59f_{i-1} + 37f_{i-2} - 9f_{i-3}\bigr] \qquad \bigl(\text{orden } O(h^4)\bigr)",
}


def _construir_df_ab(res, y_comp=None, etiqueta_comp="y(tᵢ) exacta"):
    filas = []
    for idx, fila in enumerate(res["tabla"]):
        registro = {
            "i": fila["i"],
            "tᵢ": f"{fila['t_i']:.6g}",
            "wᵢ": f"{fila['w_i']:.6f}",
            "f(tᵢ, wᵢ)": f"{fila['f(t_i, w_i)']:.6f}",
            "Origen": fila["origen"],
        }
        if y_comp is not None and np.isfinite(y_comp[idx]):
            err = abs(float(y_comp[idx]) - fila["w_i"])
            registro[etiqueta_comp] = f"{float(y_comp[idx]):.6f}"
            registro["Error absoluto"] = f"{err:.2e}" if err > 0 else "0"
        filas.append(registro)
    return pd.DataFrame(filas)


st.title("📐 EDOs — Método Multipaso de Adams-Bashforth")
st.markdown(
    "Esquema multipaso **explícito** de $2$, $3$ o $4$ pasos (orden $O(h^m)$) que reutiliza pendientes "
    "previas con solo $1$ evaluación nueva de $f$ por paso; los valores de arranque $w_1, \\dots, w_{m-1}$ "
    "se calculan con **RK4**."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_edo("adams_bashforth.md"))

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

with st.form("form_adams_bashforth"):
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
        pasos_m = st.selectbox("Pasos / orden (m)", [2, 3, 4], index=2)
    with col5:
        if modo_particion == "Número de subintervalos (n)":
            n_input = int(st.number_input("Subintervalos (n)", value=10, min_value=2, max_value=1000, step=1))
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

    calcular = st.form_submit_button("🚀 Calcular (Adams-Bashforth)", use_container_width=True)

    if calcular:
        try:
            f, expr = parsear_edo_1er_orden(funcion_str)
            res = resolver_adams_bashforth(f, a, b, y0, pasos=pasos_m, h=h_input, n=n_input)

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

            traza_arranque = go.Scatter(
                x=res["t"][: res["pasos"]],
                y=res["w"][: res["pasos"]],
                mode="markers",
                name=f"Arranque (Inicial + RK4, {res['pasos']} pts)",
                marker=dict(color="#FFD166", size=11, symbol="diamond", line=dict(color="white", width=1.1)),
                hovertemplate="Arranque<br>t: %{x:.6g}<br>w: %{y:.6g}<extra></extra>",
            )

            fig = crear_figura_edo(
                res["t"],
                res["w"],
                f=f,
                expr=expr,
                nombre_metodo=f"Adams-Bashforth AB{res['pasos']} (h = {res['h']:.6g})",
                t_ref=t_ref,
                y_ref=y_ref,
                mostrar_campo=mostrar_campo,
                trazas_extra=[traza_arranque],
            )
            df_tabla = _construir_df_ab(res, y_comp=y_comp_nodos, etiqueta_comp=etiqueta_comp)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Aproximación final w_{res['n']}", f"{res['w'][-1]:.6f}")
        c2.metric("Paso h · Esquema", f"{res['h']:.6g}  (AB{res['pasos']})")

        if y_comp_nodos is not None and np.isfinite(y_comp_nodos[-1]):
            err_final = abs(float(y_comp_nodos[-1]) - float(res["w"][-1]))
            err_max = float(np.max(np.abs(y_comp_nodos - res["w"])))
            c3.metric("y(b) exacta" if es_exacta else "y(b) ref. (RK4)", f"{float(y_comp_nodos[-1]):.6f}")
            c4.metric("Error absoluto en b", f"{err_final:.2e}", delta=f"Máx: {err_max:.2e}", delta_color="off")
        else:
            c3.metric("Pasos arranque RK4", f"{res['pasos'] - 1}")
            c4.metric("Pasos AB", f"{res['n'] - (res['pasos'] - 1)}")

        st.latex(FORMULAS_AB_LATEX[res["pasos"]])

        st.subheader("Tabla de iteraciones paso a paso")
        st.dataframe(df_tabla, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular Adams-Bashforth: {error_msg}")

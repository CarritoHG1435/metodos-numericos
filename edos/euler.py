import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from edos.metodos.graficas_edos import crear_figura_edo
from edos.metodos.metodo_euler import resolver_euler
from edos.metodos.util_edos import (
    cargar_doc_edo,
    parsear_edo_1er_orden,
    parsear_solucion_exacta,
    solucion_referencia_rk4,
)


def _construir_df_euler(res, y_comp=None, etiqueta_comp="y(tᵢ) exacta"):
    """Formatea la tabla paso a paso de Euler para visualización limpia en Streamlit."""
    filas = []
    for idx, fila in enumerate(res["tabla"]):
        registro = {
            "i": fila["i"],
            "tᵢ": f"{fila['t_i']:.6g}",
            "wᵢ": f"{fila['w_i']:.6f}",
            "f(tᵢ, wᵢ)": f"{fila['f(t_i, w_i)']:.6f}" if np.isfinite(fila["f(t_i, w_i)"]) else "—",
            "h·f(tᵢ, wᵢ)": f"{fila['h·f(t_i, w_i)']:.6f}" if np.isfinite(fila["h·f(t_i, w_i)"]) else "—",
            "wᵢ₊₁": f"{fila['w_{i+1}']:.6f}" if np.isfinite(fila["w_{i+1}"]) else "—",
        }
        if y_comp is not None and np.isfinite(y_comp[idx]):
            err = abs(float(y_comp[idx]) - fila["w_i"])
            registro[etiqueta_comp] = f"{float(y_comp[idx]):.6f}"
            registro["Error absoluto"] = f"{err:.2e}" if err > 0 else "0"
        filas.append(registro)
    return pd.DataFrame(filas)


st.title("📐 EDOs — Método de Euler")
st.markdown(
    "Aproxima la solución del Problema de Valor Inicial $y' = f(t, y)$, $y(a) = \\alpha_0$ "
    "avanzando paso a paso sobre la recta tangente ($w_{i+1} = w_i + h\\,f(t_i, w_i)$, orden $O(h)$)."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_edo("euler.md"))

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

with st.form("form_euler"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Ecuación diferencial y' = f(t, y)",
        value="y - t**2 + 1",
        help="Usa sintaxis Python/SymPy con variables 't' y 'y'. Ejemplos: y - t**2 + 1, 3*t**2, -2*y + sin(t)",
    )

    col1, col2, col3, col4 = st.columns(4)
    with col1:
        a = st.number_input("Inicio (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Fin (b)", value=2.0, format="%.6g")
    with col3:
        y0 = st.number_input("Condición inicial y(a)", value=0.5, format="%.6g")
    with col4:
        if modo_particion == "Número de subintervalos (n)":
            n_input = int(st.number_input("Subintervalos (n)", value=10, min_value=1, max_value=1000, step=1))
            h_input = None
        else:
            h_input = st.number_input("Tamaño de paso (h)", value=0.2, min_value=1e-5, format="%.6g")
            n_input = None

    sol_exacta_str = st.text_input(
        "Solución analítica exacta y(t) (opcional, para calcular error exacto)",
        value="",
        placeholder="Ej: (t + 1)**2 - 0.5*exp(t)  ó  t**3 + 2",
        help="Déjalo vacío para comparar automáticamente con una curva de referencia RK4 fina.",
    )

    c_opt1, c_opt2 = st.columns(2)
    with c_opt1:
        mostrar_campo = st.checkbox("Mostrar campo de direcciones normalizado", value=True)
    with c_opt2:
        mostrar_ref = st.checkbox("Mostrar curva exacta / referencia", value=True)

    calcular = st.form_submit_button("🚀 Calcular (Euler)", use_container_width=True)

    if calcular:
        try:
            f, expr = parsear_edo_1er_orden(funcion_str)
            res = resolver_euler(f, a, b, y0, h=h_input, n=n_input)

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
                nombre_metodo=f"Euler (h = {res['h']:.6g})",
                t_ref=t_ref,
                y_ref=y_ref,
                mostrar_campo=mostrar_campo,
                trazas_extra=[traza_inicial],
            )
            df_tabla = _construir_df_euler(res, y_comp=y_comp_nodos, etiqueta_comp=etiqueta_comp)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Aproximación final w_{res['n']}", f"{res['w'][-1]:.6f}")
        c2.metric("Paso h · Pasos n", f"{res['h']:.6g}  ({res['n']} pasos)")

        if y_comp_nodos is not None and np.isfinite(y_comp_nodos[-1]):
            err_final = abs(float(y_comp_nodos[-1]) - float(res["w"][-1]))
            err_max = float(np.max(np.abs(y_comp_nodos - res["w"])))
            c3.metric("y(b) exacta" if es_exacta else "y(b) ref. (RK4)", f"{float(y_comp_nodos[-1]):.6f}")
            c4.metric("Error absoluto en b", f"{err_final:.2e}", delta=f"Máx: {err_max:.2e}", delta_color="off")
        else:
            c3.metric("Pendiente inicial f(a, y₀)", f"{res['pendientes'][0]:.6f}")
            c4.metric("Orden del método", "O(h)")

        st.latex(
            rf"w_0 = {res['w'][0]:.6g}, \qquad "
            rf"w_{{i+1}} = w_i + h\,f(t_i, w_i) \qquad "
            rf"\bigl(h = {res['h']:.6g},\; n = {res['n']},\; \text{{orden }} O(h)\bigr)"
        )

        st.subheader("Tabla de iteraciones paso a paso")
        st.dataframe(df_tabla, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el Método de Euler: {error_msg}")

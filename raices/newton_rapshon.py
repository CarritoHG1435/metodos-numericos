import numpy as np
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from raices.metodos.metodo_newtonRaphson import newton_raphson
from util.submit_funcs import a_lambda, iniciar_plot, configurar_animacion

st.title("📉 Método de Newton-Raphson")
st.markdown(
    "Encuentra una raíz de una función continua y derivable $f(x) = 0$ mediante rectas tangentes a partir de un punto inicial $p_0$ con $f'(p_0) \\neq 0$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./raices/docs/newton_raphson.md", "r", encoding="utf-8") as f_doc:
        st.markdown(f_doc.read())

tol_default = st.session_state.get("tol_global", 1e-6)
iter_default = st.session_state.get("max_iter_global", 100)

valido = False
error_msg = None
df = None
resul = None
fig = None

with st.form("form_newton"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Función f(x)",
        value="x**3 - x - 2",
        help="Usa sintaxis de Python, ej: x**2 - 4, cos(x) - x",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Punto inicial (p₀)", value=1.0)
    with col2:
        tolerancia = st.number_input("Tolerancia", value=tol_default, min_value=1e-15, format="%.1e")
    with col3:
        max_iter = st.number_input("Máx. iteraciones", value=iter_default, min_value=1, step=10)

    calcular = st.form_submit_button("🚀 Calcular Raíz", width="stretch")
    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            dxf_expr = expr.diff()
            dxf, _ = a_lambda(dxf_expr)
            df, resul = newton_raphson(f, dxf, a, tolerancia, max_iter=int(max_iter))
            valido = True

            st.markdown(f"Función: $f(x) = {sp.latex(expr)}$, $\\; f'(x) = {sp.latex(dxf_expr)}$")
            st.text(f"Resultado: {resul}")

            fig, _ = iniciar_plot(f, expr)
            x_recta = np.array([-20.0, 20.0])
            trazas_por_iteracion = []
            for _, row in df.iterrows():
                p0_i, p1_i = float(row["p0"]), float(row["p1"])
                fi, dfi = float(f(p0_i)), float(dxf(p0_i))
                y_new_rec = dfi * (x_recta - p0_i) + fi
                trazas_por_iteracion.append([
                    go.Scatter(
                        x=x_recta,
                        y=y_new_rec,
                        mode="lines",
                        name="Recta tangente",
                        line=dict(color="#00C0F2", simplify=False),
                    ),
                    go.Scatter(
                        x=[p0_i],
                        y=[fi],
                        mode="markers",
                        name="Punto inicial (pᵢ)",
                        marker=dict(color="#FF4B4B", size=9),
                    ),
                    go.Scatter(
                        x=[p1_i],
                        y=[0.0],
                        mode="markers",
                        name="Aprox (pᵢ₊₁)",
                        marker=dict(color="#00F2A9", size=9),
                    ),
                ])

            configurar_animacion(fig, trazas_por_iteracion)
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        col_tabla, col_grafica = st.columns([0.6, 1.4], vertical_alignment="center")
        with col_grafica:
            st.plotly_chart(fig, width="stretch")
        with col_tabla:
            st.dataframe(df, width="stretch")
    else:
        st.error(f"Error al calcular la raíz: {error_msg}")

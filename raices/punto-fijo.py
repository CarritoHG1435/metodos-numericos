import numpy as np
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from raices.metodos.metodo_punto_fijo import punto_fijo
from util.submit_funcs import a_lambda, iniciar_plot, configurar_animacion

st.title("📉 Método de Punto Fijo")
st.markdown(
    "Transforma $f(x) = 0$ en una ecuación equivalente $x = g(x)$ y busca el punto fijo $g(p) = p$ en un intervalo $[a, b]$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./raices/docs/punto_fijo.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

tol_default = st.session_state.get("tol_global", 1e-6)
iter_default = st.session_state.get("max_iter_global", 100)

valido = False
mensaje = ""
df = None
resul = None
fig_f = None
fig_g = None

with st.form("form_fijo"):
    st.subheader("Parámetros de entrada")

    f_str = st.text_input(
        "Función f(x)",
        value="x**3 - x - 2",
        help="Usa sintaxis de Python, ej: x**3 - x - 2",
    )
    g_str = st.text_input(
        "Función g(x)",
        value="(x + 2)**(1/3)",
        help="Despeje x = g(x), ej: (x + 2)**(1/3)",
    )

    col1, col2, col3, col4, col5 = st.columns(5)
    with col1:
        p0 = st.number_input("Punto inicial ($p_0$)", value=1.5)
    with col2:
        a = st.number_input("Límite inferior ($a$)", value=1.0)
    with col3:
        b = st.number_input("Límite superior ($b$)", value=2.0)
    with col4:
        tolerancia = st.number_input("Tolerancia", value=tol_default, min_value=1e-15, format="%.1e")
    with col5:
        max_iter = st.number_input("Máx. iteraciones", value=iter_default, min_value=1, step=10)

    calcular = st.form_submit_button("🚀 Calcular Raíz", width="stretch")

    if calcular:
        try:
            f, expr = a_lambda(f_str)
            g, gxpr = a_lambda(g_str)

            fig_f, _ = iniciar_plot(f, expr)
            fig_g, _ = iniciar_plot(g, gxpr)

            df, resul = punto_fijo(f, g, a, b, p0, err=tolerancia, it=int(max_iter), expr=expr, gxpr=gxpr)
            valido = True

            st.markdown(f"Función: ${sp.latex(expr)} = 0 \\iff x = {sp.latex(gxpr)}$")
            st.text(f"Resultado: {resul}")

            trazas_g = []
            trazas_f = []
            for _, row in df.iterrows():
                pi_val = float(row["pi"])
                gpi_val = float(row["g(pi)"])
                fpi_val = float(f(pi_val))

                # En g(x): escalera/telaraña (pi, pi) -> (pi, g(pi)) -> (g(pi), g(pi))
                trazas_g.append([
                    go.Scatter(
                        x=[pi_val, pi_val, gpi_val],
                        y=[pi_val, gpi_val, gpi_val],
                        mode="lines",
                        name="Paso iterativo",
                        line=dict(color="#00C0F2", simplify=False),
                    ),
                    go.Scatter(
                        x=[pi_val],
                        y=[gpi_val],
                        mode="markers",
                        name="(pi, g(pi))",
                        marker=dict(color="#FFA500", size=9),
                    ),
                ])

                # En f(x): aproximación actual sobre la curva y sobre el eje x
                trazas_f.append([
                    go.Scatter(
                        x=[pi_val],
                        y=[fpi_val],
                        mode="markers",
                        name="(pi, f(pi))",
                        marker=dict(color="#00C0F2", size=9),
                    ),
                    go.Scatter(
                        x=[gpi_val],
                        y=[0],
                        mode="markers",
                        name="Aprox (g(pi))",
                        marker=dict(color="#FF4B4B", size=10),
                    ),
                ])

            configurar_animacion(fig_f, trazas_f)
            configurar_animacion(fig_g, trazas_g)

            # Agregar caja [a, b] y recta y = x después de configurar_animacion
            # para que los frames (índices 1..N) no sobrescriban estas trazas fijas.
            fig_g.add_scatter(x=[a, b, b, a, a], y=[a, a, b, b, a], mode="lines", name="Caja [a, b]", line=dict(color="white", dash="dot"))
            xy = np.linspace(-20, 20, 1000)
            fig_g.add_scatter(x=xy, y=xy, mode="lines", name="Recta identidad (y = x)", line=dict(color="#00F2A9", dash="dash"))
        except Exception as exc:
            valido = False
            mensaje = str(exc)
            if fig_g is not None:
                fig_g.add_scatter(x=[a, b, b, a, a], y=[a, a, b, b, a], mode="lines", name="Caja [a, b]", line=dict(color="white", dash="dot"))
                xy = np.linspace(-20, 20, 1000)
                fig_g.add_scatter(x=xy, y=xy, mode="lines", name="Recta identidad (y = x)", line=dict(color="#00F2A9", dash="dash"))

if calcular:
    st.divider()
    if valido:
        col_tabla, col_g, col_f = st.columns([0.8, 1.1, 1.1], vertical_alignment="center")
        with col_tabla:
            st.dataframe(df, width="stretch")
        with col_g:
            st.caption("Gráfica de $g(x)$ y recta $y = x$")
            st.plotly_chart(fig_g, width="stretch")
        with col_f:
            st.caption("Gráfica de $f(x)$")
            st.plotly_chart(fig_f, width="stretch")
    else:
        st.error(f"No es válido: {mensaje}")
        if fig_g is not None:
            st.plotly_chart(fig_g, width="stretch")

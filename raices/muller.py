import numpy as np
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from raices.metodos.metodo_muller import muller
from util.submit_funcs import a_lambda, iniciar_plot, configurar_animacion


def _formatear_valor(val):
    """Formatea valores reales o complejos para mostrarlos en texto o tabla."""
    if isinstance(val, (complex, np.complexfloating)):
        val_c = complex(val)
        signo = "+" if val_c.imag >= 0 else "-"
        return f"{val_c.real:.6f} {signo} {abs(val_c.imag):.6f}j"
    return f"{float(val):.6f}"


def _preparar_tabla_display(df):
    """Evita columnas complex128 en st.dataframe convirtiendo complejos a texto."""
    df_display = df.copy()
    for col in df_display.columns:
        if df_display[col].apply(lambda v: isinstance(v, (complex, np.complexfloating))).any():
            df_display[col] = df_display[col].apply(_formatear_valor)
    return df_display


def _coeficientes_parabola(f, p0, p1, p2):
    """Calcula coeficientes (a, b, c) de P(x) = a(x - p2)^2 + b(x - p2) + c."""
    h1 = p1 - p0
    h2 = p2 - p1
    delta1 = (f(p1) - f(p0)) / h1
    delta2 = (f(p2) - f(p1)) / h2
    a = (delta2 - delta1) / (h2 + h1)
    b = delta2 + h2 * a
    c = f(p2)
    return a, b, c


st.title("📉 Método de Müller")
st.markdown(
    "Encuentra una raíz (real o compleja) de $f(x) = 0$ aproximando la función mediante una parábola que pasa por tres puntos iniciales $(p_0, f(p_0))$, $(p_1, f(p_1))$ y $(p_2, f(p_2))$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open('./raices/docs/muller.md', 'r', encoding='utf-8') as file:
        teoria = file.read()
    st.markdown(teoria)

tol_default = st.session_state.get("tol_global", 1e-6)
iter_default = st.session_state.get("max_iter_global", 100)

valido = False
error_msg = None
df = None
df_display = None
fig = None

with st.form("form_muller"):
    st.subheader("Parámetros de entrada")

    funcion_str = st.text_input(
        "Función f(x)",
        value="x**3 - x - 2",
        help="Usa sintaxis de Python, ej: x**3 - x - 2, x**2 + 1, cos(x) - x"
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        p0 = st.number_input("Punto inicial $p_0$", value=0.0)
    with col2:
        p1 = st.number_input("Punto inicial $p_1$", value=1.0)
    with col3:
        p2 = st.number_input("Punto inicial $p_2$", value=2.0)

    col4, col5 = st.columns(2)
    with col4:
        tolerancia = st.number_input("Tolerancia", value=tol_default, min_value=1e-15, format="%.1e")
    with col5:
        max_iter = st.number_input("Máx. iteraciones", value=iter_default, min_value=1, step=10)

    calcular = st.form_submit_button("🚀 Calcular Raíz", use_container_width=True)

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            df, resul = muller(f, p0, p1, p2, err=tolerancia, max_iter=int(max_iter))
            df_display = _preparar_tabla_display(df)
            valido = True

            st.markdown(f'Función: ${sp.latex(expr)}$')
            st.text(f'Resultado: {_formatear_valor(resul) if isinstance(resul, complex) else resul}')

            fig, _ = iniciar_plot(f, expr)
            x_parab = np.linspace(-20.0, 20.0, 400)

            trazas_por_iteracion = []
            for _, row in df.iterrows():
                p0_i, p1_i, p2_i, p3_i = row['p0'], row['p1'], row['p2'], row['p3']
                a_i, b_i, c_i = _coeficientes_parabola(f, p0_i, p1_i, p2_i)

                y_parab = np.real(a_i * (x_parab - p2_i) ** 2 + b_i * (x_parab - p2_i) + c_i)

                p0_x, p0_y = float(np.real(p0_i)), float(np.real(f(p0_i)))
                p1_x, p1_y = float(np.real(p1_i)), float(np.real(f(p1_i)))
                p2_x, p2_y = float(np.real(p2_i)), float(np.real(f(p2_i)))
                p3_x = float(np.real(p3_i))

                trazas_por_iteracion.append([
                    go.Scatter(
                        x=x_parab,
                        y=y_parab,
                        mode='lines',
                        name='Parábola P(x)',
                        line=dict(color='#00C0F2', dash='dash', simplify=False)
                    ),
                    go.Scatter(
                        x=[p0_x],
                        y=[p0_y],
                        mode='markers',
                        name='(p0, f(p0))',
                        marker=dict(color='#8038FF', size=9, symbol='circle')
                    ),
                    go.Scatter(
                        x=[p1_x],
                        y=[p1_y],
                        mode='markers',
                        name='(p1, f(p1))',
                        marker=dict(color='#00F2A9', size=9, symbol='circle')
                    ),
                    go.Scatter(
                        x=[p2_x],
                        y=[p2_y],
                        mode='markers',
                        name='(p2, f(p2))',
                        marker=dict(color='#FFA500', size=9, symbol='circle')
                    ),
                    go.Scatter(
                        x=[p3_x],
                        y=[0],
                        mode='markers',
                        name='Raíz (p3)',
                        marker=dict(color='#FF4B4B', size=10, symbol='diamond')
                    ),
                ])

            configurar_animacion(fig, trazas_por_iteracion)
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        if isinstance(resul, complex):
            st.info(f"La raíz encontrada es compleja: **{_formatear_valor(resul)}** (la gráfica muestra la parte real).")
        col_tabla, col_grafica = st.columns([0.8, 1.2], vertical_alignment='center')
        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
        with col_tabla:
            st.dataframe(df_display, use_container_width=True)
    else:
        st.error(f"Error al calcular la raíz: {error_msg}")

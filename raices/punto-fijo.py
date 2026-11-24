import numpy as np
import streamlit as st
import sympy as sp
import plotly.graph_objects as go
from raices.metodos.metodo_biseccion import biseccion
from raices.metodos.metodo_punto_fijo import punto_fijo
from util.submit_funcs import a_lambda, iniciar_plot, configurar_animacion

st.title("📉 Método de Punto fijo")
st.markdown("Encuentra la raíz de una función f(x) continua, tal que se obtenga una g(x) -> g(x) = x")

with st.expander("📖 Ver fórmula y teoría"):
    with open('./raices/docs/raices_biseccion.md', 'r', encoding='utf-8') as file:
        teoria = file.read()
    st.markdown(teoria)

tol_default = st.session_state.get("tol_global", 1e-6)
iter_default = st.session_state.get("max_iter_global", 100)

with st.form("form_fijo"):
    st.subheader("Parámetros de entrada")

    f_str = st.text_input("Función f(x)", value="x**3 - x - 2", help="Usa sintaxis de Python, ej: x**2 - 4")
    g_str = st.text_input("Función g(x)", value="x**3 - 2", help="Usa sintaxis de Python, ej: x**2 - 4")

    col1, col2, col3, col4, col5 = st.columns(5)
    with col1:
        p0 = st.number_input("Punto inicial", value=1.0)
    with col2:
        a = st.number_input('Limite inferior', value=0.0)
    with col3:
        b = st.number_input('Limite superior', value=2.0)
    with col4:
        tolerancia = st.number_input("Tolerancia", value=tol_default, format="%.1e")
    with col5:
        max_iter = st.number_input("Máx. iteraciones", value=iter_default, min_value=1, step=10)

    calcular = st.form_submit_button("🚀 Calcular Raíz", use_container_width=True)
    if calcular:
        f, expr = a_lambda(f_str)
        g, gxpr = a_lambda(g_str)
        valido = True
        try:
            df, resul = punto_fijo(f,g,a,b,p0, err=tolerancia, it=max_iter)
        except Exception:
            df, resul = [], 0
            valido = False
            mensaje = str(Exception.)
        st.markdown(f'Funcion: ${sp.latex(expr)}$')
        st.text(f'Resultado: {resul}')

        fig2, _ = iniciar_plot(g, gxpr)
        fig, _ = iniciar_plot(f, expr)

        fig2.add_scatter(x = [a, b], y=[a, a], line=dict(color='white', simplify=False))
        fig2.add_scatter(x = [a, a], y=[a, b], line=dict(color='white', simplify=False))
        fig2.add_scatter(x = [b, b], y=[a, b], line=dict(color='white', simplify=False))
        fig2.add_scatter(x = [a, b], y=[b, b], line=dict(color='white', simplify=False))
        xy = np.linspace(-20,20,1000)
        fig2.add_scatter(x = xy, y= xy, name='Recta identidad')


        if valido:
            trazas_por_iteracion = []
            for _, row in df.iterrows():
                trazas_por_iteracion.append([
                    go.Scatter(
                        x=[row['gi']],
                        y=[row['gpi']],
                        mode='markers',
                        name='(pi, g(pi))',
                        line=dict(color='#00C0F2', simplify=False)
                    ),
                ])

            configurar_animacion(fig, trazas_por_iteracion)

if calcular:
    st.divider()
    if valido:
        col_tabla, col_g, col_f = st.columns([0.6, 1.4, 1.4], vertical_alignment='center')
        with col_g:
            st.plotly_chart(fig, use_container_width=True)
        with col_f:
            st.plotly_chart(fig2, use_container_width=True)
        with col_tabla:
            st.dataframe(df, use_container_width=True)
    else:
        st.markdown(f'No es valido porque: {mensaje}')
        st.plotly_chart(fig2)

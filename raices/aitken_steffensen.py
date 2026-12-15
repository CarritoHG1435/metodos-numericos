import numpy as np
import plotly.graph_objects as go
import streamlit as st
import sympy as sp

from raices.metodos.metodo_aitken_steffensen import aitken_sobre_secante, steffensen
from util.submit_funcs import a_lambda

st.title("📉 Aceleración $\\Delta^2$ de Aitken y Método de Steffensen")
st.markdown(
    "Acelera la convergencia de sucesiones iterativas mediante el operador diferencia hacia adelante "
    "$\\hat{p}_n = p_n - \\dfrac{(\\Delta p_n)^2}{\\Delta^2 p_n}$ (**Aitken**) y alcanza convergencia cuadrática "
    "sin derivadas sobre punto fijo (**Steffensen**)."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./raices/docs/aitken_steffensen.md", "r", encoding="utf-8") as file:
        st.markdown(file.read())

modo = st.radio(
    "Selecciona el esquema a ejecutar:",
    [
        "Método de Steffensen (Punto Fijo acelerado)",
        "Aceleración Δ² de Aitken sobre Secante",
    ],
    horizontal=True,
    key="aitken_modo",
)

tol_default = st.session_state.get("tol_global", 1e-6)
iter_default = st.session_state.get("max_iter_global", 100)


def _grafica_convergencia(curvas: list, titulo: str) -> go.Figure:
    fig = go.Figure()
    colores = ["#00F2A9", "#FF4B4B", "#00C0F2"]
    for idx, (nombre, pasos, errores) in enumerate(curvas):
        fig.add_trace(
            go.Scatter(
                x=pasos,
                y=errores,
                mode="lines+markers",
                name=nombre,
                line=dict(color=colores[idx % len(colores)], width=2.4),
                marker=dict(size=8),
            )
        )
    fig.update_layout(
        title=dict(text=titulo, font=dict(color="white", size=17), x=0.5, xanchor="center"),
        paper_bgcolor="#0e1117",
        plot_bgcolor="#262730",
        font=dict(color="white"),
        xaxis=dict(title="Iteración", gridcolor="rgba(255,255,255,0.1)", showline=True, linecolor="white", mirror=True),
        yaxis=dict(
            title="Error estimado |p − p*| (escala log)",
            type="log",
            gridcolor="rgba(255,255,255,0.1)",
            showline=True,
            linecolor="white",
            mirror=True,
        ),
        legend=dict(bgcolor="rgba(38, 39, 48, 0.85)", bordercolor="white", borderwidth=1),
        margin=dict(l=45, r=35, t=55, b=45),
    )
    return fig


if modo.startswith("Método de Steffensen"):
    with st.form("form_steffensen"):
        st.subheader("Parámetros de entrada (Steffensen)")
        g_str = st.text_input(
            "Función de iteración g(x) (para x = g(x))",
            value="(3 + x - 2*x**2)**(1/4)",
            help="Ejemplo del apunte para x⁴ + 2x² - x - 3 = 0: (3 + x - 2*x**2)**(1/4)",
        )
        c1, c2, c3 = st.columns(3)
        with c1:
            p0 = st.number_input("Punto inicial (p₀)", value=1.0, format="%.6g")
        with c2:
            tolerancia = st.number_input("Tolerancia", value=tol_default, min_value=1e-15, format="%.1e")
        with c3:
            max_iter = st.number_input("Máx. iteraciones", value=iter_default, min_value=1, step=10)

        calcular = st.form_submit_button("🚀 Ejecutar Método de Steffensen", type="primary", width="stretch")

    if calcular:
        st.divider()
        try:
            g_fn, g_expr = a_lambda(g_str)
            res = steffensen(g_fn, p0, err=tolerancia, max_iter=int(max_iter))
            raiz = res["raiz"]

            m1, m2, m3, m4 = st.columns(4)
            m1.metric("Punto fijo aproximado p*", f"{raiz:.10f}")
            m2.metric("Iteraciones (Steffensen)", f"{res['iteraciones']}")
            pf_label = f"{len(res['pf_seq']) - 1}" + ("" if res["pf_convergio"] else "+")
            m3.metric("Iteraciones (Punto Fijo clásico)", pf_label)
            m4.metric("Residuo |g(p*) − p*|", f"{abs(float(g_fn(raiz)) - raiz):.2e}")

            st.latex(rf"x = g(x) = {sp.latex(g_expr)} \qquad \Longrightarrow \qquad p^* \approx {raiz:.10f}")

            err_stef = np.maximum(np.abs(res["df"]["p̂ₖ (Steffensen)"].to_numpy(dtype=float) - raiz), 1e-16)
            err_pf = np.maximum(np.abs(res["pf_seq"][1:] - raiz), 1e-16)
            curvas = [
                ("Steffensen (acelerado)", list(range(1, len(err_stef) + 1)), err_stef),
            ]
            if len(err_pf) > 0:
                curvas.append(("Punto Fijo clásico", list(range(1, len(err_pf) + 1)), err_pf))

            st.plotly_chart(
                _grafica_convergencia(curvas, "Comparación de convergencia: Steffensen vs Punto Fijo clásico"),
                width="stretch",
            )

            st.subheader("Tabla de iteraciones de Steffensen")
            st.dataframe(res["df"], width="stretch", hide_index=True)
        except Exception as exc:
            st.error(f"Error al ejecutar Steffensen: {exc}")
else:
    with st.form("form_aitken_secante"):
        st.subheader("Parámetros de entrada (Aitken Δ² sobre Secante)")
        f_str = st.text_input(
            "Función f(x) = 0",
            value="x**4 + 2*x**2 - x - 3",
            help="Ejercicio de la pág. 2 del apunte: x**4 + 2*x**2 - x - 3 con p₀ = 1, p₁ = 3",
        )
        c1, c2, c3, c4 = st.columns(4)
        with c1:
            p0 = st.number_input("Punto inicial p₀", value=1.0, format="%.6g")
        with c2:
            p1 = st.number_input("Punto inicial p₁", value=3.0, format="%.6g")
        with c3:
            tolerancia = st.number_input("Tolerancia", value=tol_default, min_value=1e-15, format="%.1e")
        with c4:
            max_iter = st.number_input("Máx. iteraciones", value=iter_default, min_value=2, step=10)

        calcular = st.form_submit_button("🚀 Aplicar Δ² de Aitken a Secante", type="primary", width="stretch")

    if calcular:
        st.divider()
        try:
            f_fn, f_expr = a_lambda(f_str)
            res = aitken_sobre_secante(f_fn, p0, p1, err=tolerancia, max_iter=int(max_iter))
            raiz = res["raiz"]

            m1, m2, m3 = st.columns(3)
            m1.metric("Raíz aproximada (Aitken)", f"{raiz:.10f}")
            m2.metric("Pasos de secante generados", f"{res['iter_secante']}")
            m3.metric("|f(p*)|", f"{abs(float(f_fn(raiz))):.2e}")

            st.latex(rf"f(x) = {sp.latex(f_expr)} = 0 \qquad \Longrightarrow \qquad p^* \approx {raiz:.10f}")

            err_sec = np.maximum(np.abs(res["sec_seq"] - raiz), 1e-16)
            curvas = [("Secante original {pₙ}", list(range(len(err_sec))), err_sec)]
            if not res["df_aitken"].empty:
                err_ait = np.maximum(
                    np.abs(res["df_aitken"]["p̂ₙ (Aitken)"].to_numpy(dtype=float) - raiz),
                    1e-16,
                )
                curvas.append(("Aitken Δ² {p̂ₙ}", list(range(len(err_ait))), err_ait))

            st.plotly_chart(
                _grafica_convergencia(curvas, "Convergencia: Secante original vs Aceleración Δ² de Aitken"),
                width="stretch",
            )

            st.subheader("Tabla de aceleración Δ² de Aitken")
            st.dataframe(res["df_aitken"], width="stretch", hide_index=True)
        except Exception as exc:
            st.error(f"Error al aplicar Aitken sobre Secante: {exc}")

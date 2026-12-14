import numpy as np
import plotly.graph_objects as go
import streamlit as st

from di_numerica.integracion.metodos.metodo_cuadratura_gaussiana import (
    cuadratura_gaussiana,
    df_tabla_referencia_pesos,
    evaluar_lagrange_num,
    integral_referencia,
)
from util.submit_funcs import a_lambda, expr_a_html


def _evaluar_vectorizado(func, x_vals):
    y_vals = func(x_vals)
    if np.ndim(y_vals) == 0:
        return np.full_like(x_vals, float(y_vals), dtype=float)
    return np.asarray(y_vals, dtype=float)


def _rango_y_seguro(*arreglos):
    valores = np.concatenate([np.asarray(a, dtype=float).ravel() for a in arreglos if len(a) > 0])
    valores = valores[np.isfinite(valores)]
    if valores.size == 0:
        return [-2.0, 2.0]
    y_min = min(0.0, float(np.min(valores)))
    y_max = max(0.0, float(np.max(valores)))
    amplitud = max(y_max - y_min, 1.0)
    pad = 0.16 * amplitud
    return [y_min - pad, y_max + pad]


def _crear_grafica_gaussiana(res, f, expr):
    """Gráfica Plotly interactiva de f(x), nodos de Gauss-Legendre y polinomio interpolante."""
    a, b = res["a"], res["b"]
    n = res["n"]
    pad_x = max(0.08 * (b - a), 0.1)

    x_grid = np.linspace(a - pad_x, b + pad_x, 500)
    y_f = _evaluar_vectorizado(f, x_grid)

    x_seg = np.linspace(a, b, 250)
    y_seg = evaluar_lagrange_num(res["nodos_x"], res["nodos_y"], x_seg)

    fig = go.Figure()

    # Polinomio interpolante por los n nodos de Gauss-Legendre (área exacta = aproximación)
    fig.add_trace(
        go.Scatter(
            x=x_seg,
            y=y_seg,
            mode="lines",
            fill="tozeroy",
            fillcolor="rgba(0, 192, 242, 0.24)",
            name=f"Polinomio en nodos de Gauss (grado {n - 1})",
            line=dict(color="#00C0F2", width=2.3),
        )
    )

    # Curva original f(x)
    fig.add_trace(
        go.Scatter(
            x=x_grid,
            y=y_f,
            mode="lines",
            name="f(x) original",
            line=dict(color="#FF4B4B", width=2.5),
        )
    )

    # Líneas verticales y marcadores de los n nodos
    xs_stems, ys_stems, hovers = [], [], []
    for i in range(n):
        xi = float(res["nodos_x"][i])
        yi = float(res["nodos_y"][i])
        ti = float(res["nodos_t"][i])
        ci = float(res["pesos_c"][i])
        ap = float(res["aportes"][i])
        xs_stems.extend([xi, xi, None])
        ys_stems.extend([0.0, yi, None])
        hovers.append(
            f"<b>Nodo i = {i + 1}</b><br>"
            f"tᵢ ∈ [-1, 1]: {ti:.6f}<br>"
            f"Peso cᵢ: {ci:.6f}<br>"
            f"xᵢ ∈ [a, b]: {xi:.6f}<br>"
            f"f(xᵢ): {yi:.6f}<br>"
            f"Aporte: {ap:.6f}"
        )

    fig.add_trace(
        go.Scatter(
            x=xs_stems,
            y=ys_stems,
            mode="lines",
            line=dict(color="rgba(0, 242, 169, 0.45)", width=1.2, dash="dash"),
            hoverinfo="skip",
            showlegend=False,
        )
    )
    fig.add_trace(
        go.Scatter(
            x=res["nodos_x"],
            y=res["nodos_y"],
            mode="markers",
            name=f"Nodos de Gauss-Legendre (n = {n})",
            marker=dict(color="#00F2A9", size=10, line=dict(color="white", width=1.2)),
            hovertext=hovers,
            hoverinfo="text",
        )
    )

    titulo = f"{expr_a_html(expr)}  —  <i>Cuadratura Gaussiana Simple (n = {n})</i>"
    fig.update_layout(
        title=dict(text=titulo, font=dict(color="white", size=17), x=0.5, xanchor="center"),
        paper_bgcolor="#0e1117",
        plot_bgcolor="#262730",
        font=dict(color="white"),
        hovermode="closest",
        xaxis=dict(
            title="x",
            range=[a - pad_x, b + pad_x],
            showgrid=True,
            gridcolor="rgba(255, 255, 255, 0.1)",
            zeroline=True,
            zerolinecolor="white",
            zerolinewidth=1.2,
            showline=True,
            linecolor="white",
            mirror=True,
        ),
        yaxis=dict(
            title="y",
            range=_rango_y_seguro(y_f, y_seg, res["nodos_y"]),
            showgrid=True,
            gridcolor="rgba(255, 255, 255, 0.1)",
            zeroline=True,
            zerolinecolor="white",
            zerolinewidth=1.2,
            showline=True,
            linecolor="white",
            mirror=True,
        ),
        legend=dict(
            bgcolor="rgba(38, 39, 48, 0.85)",
            bordercolor="white",
            borderwidth=1,
            font=dict(color="white"),
        ),
        margin=dict(l=40, r=40, t=60, b=50),
    )
    return fig


st.title("🧱 Integración Numérica — Cuadratura Gaussiana")
st.markdown(
    "Aproxima $\\int_a^b f(x)\\,dx$ en forma **simple** transformando el intervalo $[a, b] \\to [-1, 1]$ "
    "y utilizando los nodos $t_i$ y pesos $c_i$ de Gauss-Legendre (exacta para polinomios de grado $\\le 2n - 1$)."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/cuadratura_gaussiana.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

with st.expander("📋 Tabla de nodos y pesos de Gauss-Legendre (obtenidos aparte, hasta grado n = 5)", expanded=False):
    st.caption(
        "Los nodos tᵢ (raíces del polinomio de Legendre Pₙ(t)) y los pesos cᵢ se obtienen aparte "
        "y se emplean directamente en la fórmula de cuadratura."
    )
    st.dataframe(df_tabla_referencia_pesos(), use_container_width=True, hide_index=True)

valido = False
error_msg = None
res = None
expr = None
ref_exacta = None
fig = None

with st.form("form_cuadratura_gaussiana"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Función f(x)",
        value="x**2 * sin(3*x - 2)",
        help="Usa sintaxis Python/SymPy, ej: x**2 * sin(3*x - 2), 3*x - x**2 + x**3, exp(-x**2)",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Límite inferior (a)", value=2.0, format="%.6g")
    with col2:
        b = st.number_input("Límite superior (b)", value=5.0, format="%.6g")
    with col3:
        n = st.selectbox("Grado / número de puntos (n)", [2, 3, 4, 5], index=1)

    calcular = st.form_submit_button("🚀 Calcular Integral (Cuadratura Gaussiana)", use_container_width=True)

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = cuadratura_gaussiana(f, a, b, n=n)
            ref_exacta = integral_referencia(f, a, b)
            fig = _crear_grafica_gaussiana(res, f, expr)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Integral (n = {res['n']})", f"{res['integral']:.9f}")
        if ref_exacta is not None:
            err_abs = abs(ref_exacta - res["integral"])
            err_rel = (err_abs / abs(ref_exacta) * 100.0) if abs(ref_exacta) > 1e-15 else 0.0
            c2.metric("Valor exacto (ref.)", f"{ref_exacta:.9f}")
            c3.metric("Error absoluto", f"{err_abs:.2e}")
            c4.metric("Error relativo", f"{err_rel:.6f}%")
        else:
            c2.metric("Grado exacto (2n − 1)", f"{res['grado_exactitud']}")
            c3.metric("Nodos evaluados", f"{res['n']}")
            c4.metric("Suma de pesos ∑cᵢ", f"{float(np.sum(res['pesos_c'])):.6f}")

        st.latex(
            rf"x(t) = \frac{{(t + 1)({res['b']:g} - ({res['a']:g}))}}{{2}} + {res['a']:g}, \qquad "
            rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
            rf"\frac{{{res['b'] - res['a']:g}}}{{2}}\sum_{{i=1}}^{{{res['n']}}} c_i\,f(x_i) "
            rf"\qquad \bigl(\text{{exacta grado }} \le {res['grado_exactitud']}\bigr)"
        )

        st.subheader(f"Evaluación con los nodos y pesos tabulados (n = {res['n']})")
        df_ev_fmt = res["df_evaluacion"].copy()
        for col_num in [
            "tᵢ ∈ [-1, 1]",
            "Peso cᵢ",
            "xᵢ ∈ [a, b]",
            "f(xᵢ)",
            "cᵢ · f(xᵢ)",
            "Aporte ((b−a)/2)·cᵢ·f(xᵢ)",
        ]:
            df_ev_fmt[col_num] = df_ev_fmt[col_num].map(lambda v: f"{v:.8f}")
        st.dataframe(df_ev_fmt, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular la Cuadratura Gaussiana: {error_msg}")

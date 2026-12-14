import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go

from di_numerica.integracion.metodos.metodo_rombert import metodo, rombert
from di_numerica.integracion.metodos.metodo_trapecio import integral_referencia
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


def _construir_df_romberg(mtx, a, b):
    """Construye el DataFrame triangular inferior de la matriz de Romberg R_{i,j}."""
    n = mtx.shape[0]
    datos = {
        "i": list(range(n)),
        "Nᵢ = 2ⁱ": [2 ** i for i in range(n)],
        "hᵢ": [f"{(b - a) / (2 ** i):.6g}" for i in range(n)],
    }
    for j in range(n):
        orden = 2 * (j + 1)
        col_nombre = f"R_i,{j} · O(h^{orden})"
        datos[col_nombre] = [
            f"{mtx[i, j]:.9f}" if i >= j else ""
            for i in range(n)
        ]
    return pd.DataFrame(datos)


def _crear_grafica_romberg(f, expr, a, b, n):
    """Gráfica Plotly interactiva (sin animación) de f(x) y los trapecios del último nivel N = 2^{n-1}."""
    pad_x = max(0.08 * (b - a), 0.1)
    x_grid = np.linspace(a - pad_x, b + pad_x, 500)
    y_f = _evaluar_vectorizado(f, x_grid)

    n_sub = 2 ** (n - 1)
    n_sub_plot = min(n_sub, 64)
    xs_trap = np.linspace(a, b, n_sub_plot + 1)
    ys_trap = _evaluar_vectorizado(f, xs_trap)

    fig = go.Figure()

    # Área aproximada por la regla del trapecio en la partición fina
    etiqueta_trap = (
        f"Trapecios nivel final (N = {n_sub})"
        if n_sub <= 64
        else f"Trapecios (vista con {n_sub_plot} de {n_sub} subintervalos)"
    )
    fig.add_trace(go.Scatter(
        x=xs_trap,
        y=ys_trap,
        mode="lines",
        fill="tozeroy",
        fillcolor="rgba(0, 192, 242, 0.24)",
        name=etiqueta_trap,
        line=dict(color="#00C0F2", width=2.2),
    ))

    # Líneas divisorias verticales cuando la partición es legible
    if n_sub <= 32:
        xs_v, ys_v = [], []
        for xi, yi in zip(xs_trap, ys_trap):
            xs_v.extend([xi, xi, None])
            ys_v.extend([0.0, yi, None])
        fig.add_trace(go.Scatter(
            x=xs_v,
            y=ys_v,
            mode="lines",
            name="Partición xᵢ",
            line=dict(color="rgba(255, 255, 255, 0.4)", width=1.0, dash="dot"),
            hoverinfo="skip",
        ))

    # Curva original f(x)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_f,
        mode="lines",
        name="f(x) original",
        line=dict(color="#FF4B4B", width=2.5),
    ))

    # Nodos de evaluación del último nivel (cuando son legibles)
    if n_sub <= 32:
        fig.add_trace(go.Scatter(
            x=xs_trap,
            y=ys_trap,
            mode="markers",
            name="Nodos (xᵢ, f(xᵢ))",
            marker=dict(color="#00F2A9", size=8 if n_sub > 8 else 10, line=dict(color="white", width=1)),
            hovertemplate="x: %{x:.6g}<br>f(x): %{y:.6g}<extra></extra>",
        ))

    titulo = f"{expr_a_html(expr)}  —  <i>Método de Romberg (n = {n}, N = {n_sub})</i>"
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
            range=_rango_y_seguro(y_f, ys_trap),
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


st.title("🧱 Integración Numérica — Método de Romberg")
st.markdown(
    "Aproxima $\\int_a^b f(x)\\,dx$ aplicando **Extrapolación de Richardson** sobre la "
    "**Regla del Trapecio Compuesta** con particiones $N_i = 2^i$ mediante la matriz $R_{i, j}$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/romberg.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

valido = False
error_msg = None
aprox = None
mtx = None
expr = None
ref_exacta = None
df_matriz = None
fig = None

with st.form("form_romberg"):
    st.subheader("Parámetros de entrada")

    funcion_str = st.text_input(
        "Función f(x)",
        value="sin(2*x) + 1.5",
        help="Usa sintaxis Python/SymPy, ej: sin(x), sin(2*x) + 1.5, exp(3*x) * sin(x + 2)**2",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Límite inferior (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Límite superior (b)", value=3.0, format="%.6g")
    with col3:
        n = int(st.number_input("Niveles de Romberg (n)", value=5, min_value=2, max_value=12, step=1))

    calcular = st.form_submit_button("🚀 Calcular Integral (Romberg)", use_container_width=True)

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            aprox, mtx = rombert(metodo, f, a, b, n)
            if not np.all(np.isfinite(mtx)):
                raise ValueError("La función produjo valores no finitos en el intervalo [a, b].")

            ref_exacta = integral_referencia(f, a, b)
            df_matriz = _construir_df_romberg(mtx, a, b)
            fig = _crear_grafica_romberg(f, expr, a, b, n)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Integral R_{n - 1},{n - 1}", f"{aprox:.9f}")
        if ref_exacta is not None:
            err_abs = abs(ref_exacta - aprox)
            err_rel = (err_abs / abs(ref_exacta) * 100.0) if abs(ref_exacta) > 1e-15 else 0.0
            c2.metric("Valor exacto (ref.)", f"{ref_exacta:.9f}")
            c3.metric("Error absoluto", f"{err_abs:.2e}")
            c4.metric("Error relativo", f"{err_rel:.6f}%")
        else:
            diff_ult = abs(mtx[n - 1, n - 1] - mtx[n - 2, n - 2])
            c2.metric("Subintervalos máx.", f"{2 ** (n - 1)}")
            c3.metric("|Rₙ₋₁,ₙ₋₁ − Rₙ₋₂,ₙ₋₂|", f"{diff_ult:.2e}")
            c4.metric("Orden final", f"O(h^{2 * n})")

        st.latex(
            rf"R_{{i, 0}} = T(2^i), \qquad "
            rf"R_{{i, j}} = R_{{i, j - 1}} + \frac{{R_{{i, j - 1}} - R_{{i - 1, j - 1}}}}{{4^j - 1}} "
            rf"\qquad \bigl(\text{{orden final }} O(h^{{{2 * n}}})\bigr)"
        )

        st.subheader("Matriz de Romberg $R_{i, j}$")
        st.dataframe(df_matriz, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el Método de Romberg: {error_msg}")

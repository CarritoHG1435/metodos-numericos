import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from di_numerica.derivacion.metodos.metodo_richardson import (
    METODOS_2_PUNTOS,
    richardson,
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
        return [-5.0, 5.0]
    y_min, y_max = float(np.min(valores)), float(np.max(valores))
    amplitud = max(y_max - y_min, 1.0)
    pad = 0.2 * amplitud
    return [y_min - pad, y_max + pad]


def _construir_df_matriz(mtx, h):
    """Construye el DataFrame triangular inferior de la matriz de Richardson N_{i,j}."""
    n = mtx.shape[0]
    datos = {
        "i": list(range(n)),
        "hᵢ": [f"{h / (2 ** i):.6g}" for i in range(n)],
    }
    for j in range(n):
        orden = j + 1
        col_nombre = f"N_i,{j} · O(h)" if orden == 1 else f"N_i,{j} · O(h^{orden})"
        datos[col_nombre] = [
            f"{mtx[i, j]:.9f}" if i >= j else ""
            for i in range(n)
        ]
    return pd.DataFrame(datos)


def _crear_grafica_tangentes(f, expr, x0, h, aprox_inicial, aprox_final, df_exacta=None):
    """Gráfica Plotly interactiva (sin animación) comparando tangente inicial, extrapolada y exacta."""
    f0 = float(f(x0))
    span = max(2.5 * h, 0.35)
    x_grid = np.linspace(x0 - span, x0 + span, 400)
    y_f = _evaluar_vectorizado(f, x_grid)

    dx_tan = 0.65 * span
    x_tan = np.array([x0 - dx_tan, x0 + dx_tan])
    y_tan_ini = f0 + aprox_inicial * (x_tan - x0)
    y_tan_fin = f0 + aprox_final * (x_tan - x0)

    fig = go.Figure()
    y_refs = [y_f, y_tan_ini, y_tan_fin]

    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_f,
        mode="lines",
        name="f(x) original",
        line=dict(color="#FF4B4B", width=2.4),
    ))

    fig.add_trace(go.Scatter(
        x=x_tan,
        y=y_tan_ini,
        mode="lines",
        name=f"Tangente base N₀,₀ = {aprox_inicial:.6f}",
        line=dict(color="#FFA500", width=2.0, dash="dot"),
    ))

    fig.add_trace(go.Scatter(
        x=x_tan,
        y=y_tan_fin,
        mode="lines",
        name=f"Tangente Richardson = {aprox_final:.6f}",
        line=dict(color="#00C0F2", width=2.8),
    ))

    if df_exacta is not None and np.isfinite(df_exacta):
        y_tan_ex = f0 + df_exacta * (x_tan - x0)
        y_refs.append(y_tan_ex)
        fig.add_trace(go.Scatter(
            x=x_tan,
            y=y_tan_ex,
            mode="lines",
            name=f"Tangente exacta f'(x₀) = {df_exacta:.6f}",
            line=dict(color="#C084FC", width=2.0, dash="dash"),
        ))

    fig.add_trace(go.Scatter(
        x=[x0],
        y=[f0],
        mode="markers",
        name="Punto evaluado (x₀, f(x₀))",
        marker=dict(color="#FFD166", size=12, symbol="diamond", line=dict(color="white", width=1.2)),
        hovertemplate="x₀: %{x:.6g}<br>f(x₀): %{y:.6g}<extra></extra>",
    ))

    titulo = f"{expr_a_html(expr)}  —  <i>Extrapolación de Richardson en x<sub>0</sub> = {x0:g}</i>"
    fig.update_layout(
        title=dict(text=titulo, font=dict(color="white", size=17), x=0.5, xanchor="center"),
        paper_bgcolor="#0e1117",
        plot_bgcolor="#262730",
        font=dict(color="white"),
        hovermode="closest",
        xaxis=dict(
            title="x",
            range=[x0 - span, x0 + span],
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
            range=_rango_y_seguro(*y_refs),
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


st.title("⚡ Derivación Numérica — Extrapolación de Richardson")
st.markdown(
    "Acelera la precisión de la **fórmula de derivación de 2 puntos** ($O(h)$) combinando aproximaciones en pasos "
    "$h, h/2, h/4, \\dots$ mediante la matriz triangular $N_{i, j}$ hasta alcanzar orden $O(h^n)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/derivacion/docs/richardson.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

valido = False
error_msg = None
aprox = None
mtx = None
expr = None
df_exacta = None
df_matriz = None
fig_tan = None

with st.form("form_richardson"):
    st.subheader("Parámetros de entrada")

    funcion_str = st.text_input(
        "Función f(x)",
        value="3*x*cos(x)",
        help="Usa sintaxis Python/SymPy, ej: 3*x*cos(x), sin(2*x), exp(-x**2)",
    )

    opciones_2pts = {info["nombre"]: clave for clave, info in METODOS_2_PUNTOS.items()}
    nombre_sel = st.selectbox(
        "Variante de 2 puntos",
        list(opciones_2pts.keys()),
        index=0,
    )
    clave_metodo = opciones_2pts[nombre_sel]
    info_metodo = METODOS_2_PUNTOS[clave_metodo]

    col1, col2, col3 = st.columns(3)
    with col1:
        x0 = st.number_input("Punto inicial x₀", value=0.5, format="%.6g")
    with col2:
        h = st.number_input("Paso inicial h (> 0)", value=0.1, min_value=1e-6, step=0.05, format="%.6g")
    with col3:
        n = int(st.number_input("Niveles de extrapolación (n)", value=4, min_value=2, max_value=10, step=1))

    calcular = st.form_submit_button("🚀 Calcular con Richardson", use_container_width=True)

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            aprox, mtx = richardson(info_metodo["func"], f, x0, h, n)

            sym_x = sp.Symbol("x")
            dexpr = sp.diff(expr, sym_x)
            try:
                val_ex = complex(sp.N(dexpr.subs(sym_x, x0)))
                df_exacta = float(val_ex.real) if abs(val_ex.imag) < 1e-12 else None
            except Exception:
                df_exacta = None

            df_matriz = _construir_df_matriz(mtx, h)
            fig_tan = _crear_grafica_tangentes(f, expr, x0, h, mtx[0, 0], aprox, df_exacta=df_exacta)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Aproximación N_{n - 1},{n - 1}", f"{aprox:.9f}")
        if df_exacta is not None:
            err_abs = abs(df_exacta - aprox)
            err_rel = (err_abs / abs(df_exacta) * 100.0) if abs(df_exacta) > 1e-15 else 0.0
            c2.metric("Derivada exacta f'(x₀)", f"{df_exacta:.9f}")
            c3.metric("Error absoluto", f"{err_abs:.2e}")
            c4.metric("Error relativo", f"{err_rel:.6f}%")
        else:
            diff_ult = abs(mtx[n - 1, n - 1] - mtx[n - 2, n - 2])
            c2.metric("Derivada exacta", "N/A")
            c3.metric("|Nₙ₋₁,ₙ₋₁ − Nₙ₋₂,ₙ₋₂|", f"{diff_ult:.2e}")
            c4.metric("Orden final", f"O(h^{n})")

        st.latex(
            rf"{info_metodo['formula_base_latex']} \qquad \Longrightarrow \qquad "
            rf"N_{{i, j}} = N_{{i, j-1}} + \frac{{N_{{i, j-1}} - N_{{i-1, j-1}}}}{{2^j - 1}} "
            rf"\qquad \bigl(\text{{orden final }} O(h^{{{n}}})\bigr)"
        )

        st.subheader("Matriz de Extrapolación de Richardson $N_{i, j}$")
        st.dataframe(df_matriz, use_container_width=True, hide_index=True)

        st.plotly_chart(fig_tan, use_container_width=True)
    else:
        st.error(f"Error al calcular la Extrapolación de Richardson: {error_msg}")

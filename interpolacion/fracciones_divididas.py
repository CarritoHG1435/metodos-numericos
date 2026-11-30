import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from interpolacion.metodos.metodo_frac_div import frac_div, tabla_frac_div
from util.submit_funcs import expr_a_html


def _evaluar_vectorizado(expr, x_vals):
    """Evalúa una expresión de SymPy sobre un arreglo NumPy, incluso si es constante."""
    sym_x = sp.Symbol("x")
    func = sp.lambdify(sym_x, expr, "numpy")
    y_vals = func(x_vals)
    if np.ndim(y_vals) == 0:
        return np.full_like(x_vals, float(y_vals), dtype=float)
    return np.asarray(y_vals, dtype=float)


def _construir_df_diferencias(xs, matr):
    """Formatea la matriz triangular inferior de diferencias divididas para mostrarla en tabla."""
    n = len(xs)
    datos = {"x_i": [f"{v:g}" for v in xs]}
    for j in range(n):
        col_nombre = "f[x_i]" if j == 0 else f"Orden {j}"
        datos[col_nombre] = [
            f"{matr[i, j]:.6f}" if i >= j else ""
            for i in range(n)
        ]
    return pd.DataFrame(datos)


def _crear_grafica_interactiva(pol, xs, ys, matr, x_eval=None, y_eval=None, mostrar_parciales=False):
    """Construye una gráfica Plotly interactiva (sin animación) para diferencias divididas."""
    x_min, x_max = min(xs), max(xs)
    if x_eval is not None:
        x_min = min(x_min, x_eval)
        x_max = max(x_max, x_eval)

    amplitud_x = max(x_max - x_min, 2.0)
    pad_x = 0.2 * amplitud_x
    x_grid = np.linspace(x_min - pad_x, x_max + pad_x, 500)
    y_grid = _evaluar_vectorizado(pol, x_grid)

    fig = go.Figure()

    # Curva del polinomio interpolante completo P(x)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_grid,
        mode="lines",
        name=f"P_{len(xs) - 1}(x) Newton",
        line=dict(color="#00C0F2", width=2.5),
    ))

    # Aproximaciones parciales opcionales P_0(x), ..., P_{n-1}(x)
    if mostrar_parciales and len(xs) > 2:
        sym_x = sp.Symbol("x")
        pol_parcial = sp.Float(matr[0, 0])
        for k in range(1, len(xs) - 1):
            factor = 1
            for j in range(k):
                factor *= (sym_x - xs[j])
            pol_parcial += matr[k, k] * factor
            y_parc = _evaluar_vectorizado(pol_parcial, x_grid)
            fig.add_trace(go.Scatter(
                x=x_grid,
                y=y_parc,
                mode="lines",
                name=f"P_{k}(x)",
                line=dict(width=1.4, dash="dot"),
            ))

    # Puntos originales (x_i, y_i)
    fig.add_trace(go.Scatter(
        x=xs,
        y=ys,
        mode="markers",
        name="Puntos (x_i, f_i)",
        marker=dict(color="#00F2A9", size=10, line=dict(color="white", width=1)),
        hovertemplate="x: %{x}<br>y: %{y}<extra></extra>",
    ))

    # Punto evaluado opcional (x*, P(x*))
    if x_eval is not None and y_eval is not None:
        fig.add_trace(go.Scatter(
            x=[x_eval],
            y=[y_eval],
            mode="markers",
            name="Evaluación P(x*)",
            marker=dict(color="#FF4B4B", size=11, symbol="diamond"),
            hovertemplate="x*: %{x}<br>P(x*): %{y}<extra></extra>",
        ))

    extras = list(ys) + ([y_eval] if y_eval is not None else [])
    y_todos = np.concatenate([y_grid, np.asarray(extras, dtype=float)])
    y_min, y_max = float(np.nanmin(y_todos)), float(np.nanmax(y_todos))
    amplitud_y = max(y_max - y_min, 2.0)
    pad_y = 0.15 * amplitud_y

    titulo = expr_a_html(sp.expand(pol)).replace("f(x) =", "P(x) =")
    fig.update_layout(
        title=dict(text=titulo, font=dict(color="white", size=18), x=0.5, xanchor="center"),
        paper_bgcolor="#0e1117",
        plot_bgcolor="#262730",
        font=dict(color="white"),
        hovermode="closest",
        xaxis=dict(
            title="x",
            range=[x_min - pad_x, x_max + pad_x],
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
            title="P(x)",
            range=[y_min - pad_y, y_max + pad_y],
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


st.title("〰️ Interpolación por Diferencias Divididas")
st.markdown(
    "Construye el polinomio interpolante $P_n(x)$ en la forma de Newton mediante la tabla de diferencias divididas a partir de los puntos $(x_i, y_i)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./interpolacion/docs/fracciones_divididas.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "frac_div_df" not in st.session_state:
    st.session_state.frac_div_df = pd.DataFrame({
        "x": [1.0, 1.2, 1.4, 1.6],
        "y": [0.841471, 1.342136, 1.931481, 2.558908],
    })
if "frac_div_ver" not in st.session_state:
    st.session_state.frac_div_ver = 0

valido = False
error_msg = None
pol = None
pol_expandido = None
matr = None
df_tabla = None
xs = []
ys = []
x_eval = None
y_eval = None
fig = None

st.subheader("Puntos de interpolación $(x_i, y_i)$")
st.caption("Edita las celdas, usa los botones para agregar o quitar puntos, o selecciona filas en la tabla para eliminarlas.")

tabla_editada = st.data_editor(
    st.session_state.frac_div_df,
    num_rows="dynamic",
    use_container_width=True,
    column_config={
        "x": st.column_config.NumberColumn("x", format="%.6g", required=False),
        "y": st.column_config.NumberColumn("y = f(x)", format="%.6g", required=False),
    },
    key=f"editor_frac_div_{st.session_state.frac_div_ver}",
)

df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)
col_add, col_del, col_count = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
with col_add:
    if st.button("➕ Agregar punto", key="frac_div_add", use_container_width=True):
        nuevo_x = float(df_actual["x"].dropna().iloc[-1]) + 0.2 if not df_actual["x"].dropna().empty else 0.0
        st.session_state.frac_div_df = pd.concat(
            [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0]})],
            ignore_index=True,
        )
        st.session_state.frac_div_ver += 1
        st.rerun()
with col_del:
    if st.button("➖ Quitar último punto", key="frac_div_del", disabled=(len(df_actual) <= 1), use_container_width=True):
        st.session_state.frac_div_df = df_actual.iloc[:-1].copy()
        st.session_state.frac_div_ver += 1
        st.rerun()
with col_count:
    st.caption(f"Puntos actuales: **{len(df_actual)}**")

col_eval, col_opt = st.columns([0.6, 0.4], vertical_alignment="bottom")
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar P(x) en un punto (opcional)",
        value="",
        help="Deja vacío si solo deseas obtener el polinomio; ej: 1.3",
        key="frac_div_x_eval",
    )
with col_opt:
    mostrar_parciales = st.checkbox(
        "Mostrar polinomios parciales Pₖ(x) en la gráfica",
        value=False,
        key="frac_div_parciales",
    )

calcular = st.button("🚀 Calcular Polinomio", type="primary", use_container_width=True, key="frac_div_calc")

if calcular:
    try:
        df_limpio = df_actual
        if df_limpio.empty:
            raise ValueError("Debes ingresar al menos un punto (x, y).")
        if df_limpio["x"].isna().any() or df_limpio["y"].isna().any():
            raise ValueError("Todas las filas usadas deben tener valores válidos en x y en y.")

        xs = [float(v) for v in df_limpio["x"].tolist()]
        ys = [float(v) for v in df_limpio["y"].tolist()]

        if len(set(xs)) != len(xs):
            raise ValueError("Los valores de x deben ser distintos entre sí para evitar división entre cero.")

        x_arr = np.asarray(xs, dtype=float)
        y_arr = np.asarray(ys, dtype=float)

        matr = tabla_frac_div(x_arr, y_arr)
        pol = frac_div(x_arr, y_arr)
        pol_expandido = sp.expand(pol)
        df_tabla = _construir_df_diferencias(xs, matr)

        if x_eval_str.strip():
            x_eval = float(sp.sympify(x_eval_str.strip()).evalf())
            y_eval = float(sp.N(pol.subs(sp.Symbol("x"), x_eval)))

        fig = _crear_grafica_interactiva(
            pol,
            xs,
            ys,
            matr,
            x_eval=x_eval,
            y_eval=y_eval,
            mostrar_parciales=mostrar_parciales,
        )
        valido = True
    except Exception as exc:
        error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        st.subheader("Polinomio interpolante obtenido")
        st.markdown("**Forma de Newton (diferencias divididas):**")
        st.latex(f"P_{{{len(xs) - 1}}}(x) = {sp.latex(pol)}")
        st.markdown("**Forma simplificada:**")
        st.latex(f"P_{{{len(xs) - 1}}}(x) = {sp.latex(pol_expandido)}")
        st.caption(f"Forma en Python: `{pol_expandido}`")

        if x_eval is not None and y_eval is not None:
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$P({x_eval:g}) = {y_eval:.6f}$**")

        col_tabla, col_grafica = st.columns([0.85, 1.15], vertical_alignment="top")
        with col_tabla:
            st.markdown("**Tabla de diferencias divididas**")
            st.dataframe(df_tabla, use_container_width=True)
            with st.expander("🧩 Coeficientes aₖ de la diagonal"):
                for k in range(len(xs)):
                    st.latex(f"a_{{{k}}} = {matr[k, k]:.6f}")

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el polinomio por diferencias divididas: {error_msg}")

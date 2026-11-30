import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from interpolacion.metodos.metodo_neville import matriz_neville, neville
from util.submit_funcs import expr_a_html


def _evaluar_vectorizado(expr, x_vals):
    """Evalúa una expresión de SymPy sobre un arreglo NumPy, incluso si es constante."""
    sym_x = sp.Symbol("x")
    func = sp.lambdify(sym_x, expr, "numpy")
    y_vals = func(x_vals)
    if np.ndim(y_vals) == 0:
        return np.full_like(x_vals, float(y_vals), dtype=float)
    return np.asarray(y_vals, dtype=float)


def _construir_df_neville(xs, matrix_nev, x_eval=None):
    """Formatea la matriz N de Neville numéricamente (si hay x*) o simbólicamente."""
    n = len(xs)
    sym_x = sp.Symbol("x")
    datos = {"x_i": [f"{v:g}" for v in xs]}
    for j in range(n):
        col_nombre = f"N_i,{j}"
        columna = []
        for i in range(n):
            if i < j:
                columna.append("")
            elif x_eval is not None:
                val = float(sp.N(matrix_nev[i][j].subs(sym_x, x_eval)))
                columna.append(f"{val:.6f}")
            else:
                columna.append(str(sp.simplify(matrix_nev[i][j])))
        datos[col_nombre] = columna
    return pd.DataFrame(datos)


def _crear_grafica_interactiva(pol, xs, ys, matrix_nev, x_eval=None, y_eval=None, mostrar_subpols=False):
    """Construye una gráfica Plotly interactiva (sin animación) para Neville."""
    x_min, x_max = min(xs), max(xs)
    if x_eval is not None:
        x_min = min(x_min, x_eval)
        x_max = max(x_max, x_eval)

    amplitud_x = max(x_max - x_min, 2.0)
    pad_x = 0.2 * amplitud_x
    x_grid = np.linspace(x_min - pad_x, x_max + pad_x, 500)
    y_grid = _evaluar_vectorizado(pol, x_grid)

    fig = go.Figure()

    # Curva principal P_{0,...,n}(x)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_grid,
        mode="lines",
        name=f"P_{len(xs) - 1}(x) Neville",
        line=dict(color="#00C0F2", width=2.5),
    ))

    # Subpolinomios intermedios opcionales de la columna anterior (grado n-2)
    if mostrar_subpols and len(xs) > 2:
        n = len(xs)
        for j in range(1, n - 1):
            sub_pol = sp.expand(matrix_nev[n - 1][j])
            y_sub = _evaluar_vectorizado(sub_pol, x_grid)
            fig.add_trace(go.Scatter(
                x=x_grid,
                y=y_sub,
                mode="lines",
                name=f"N_{n - 1},{j}(x)",
                line=dict(width=1.4, dash="dot"),
            ))

    # Puntos de interpolación
    fig.add_trace(go.Scatter(
        x=xs,
        y=ys,
        mode="markers",
        name="Puntos (xᵢ, yᵢ)",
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

    titulo = expr_a_html(pol).replace("f(x) =", "P(x) =")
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


st.title("〰️ Interpolación de Neville")
st.markdown(
    "Construye y evalúa de forma recursiva el polinomio interpolante mediante la matriz $N$ de Neville a partir de los puntos $(x_i, y_i)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./interpolacion/docs/neville.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "neville_df" not in st.session_state:
    st.session_state.neville_df = pd.DataFrame({
        "x": [1.0, 1.2, 1.4, 1.6],
        "y": [0.841471, 1.342136, 1.931481, 2.558908],
    })
if "neville_ver" not in st.session_state:
    st.session_state.neville_ver = 0

valido = False
error_msg = None
pol = None
matrix_nev = None
df_tabla = None
xs = []
ys = []
x_eval = None
y_eval = None
fig = None

st.subheader("Puntos de interpolación $(x_i, y_i)$")
st.caption("Edita las celdas, usa los botones para agregar o quitar puntos, o selecciona filas en la tabla para eliminarlas.")

tabla_editada = st.data_editor(
    st.session_state.neville_df,
    num_rows="dynamic",
    use_container_width=True,
    column_config={
        "x": st.column_config.NumberColumn("x", format="%.6g", required=False),
        "y": st.column_config.NumberColumn("y = f(x)", format="%.6g", required=False),
    },
    key=f"editor_neville_{st.session_state.neville_ver}",
)

df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)
col_add, col_del, col_count = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
with col_add:
    if st.button("➕ Agregar punto", key="neville_add", use_container_width=True):
        nuevo_x = float(df_actual["x"].dropna().iloc[-1]) + 0.2 if not df_actual["x"].dropna().empty else 0.0
        st.session_state.neville_df = pd.concat(
            [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0]})],
            ignore_index=True,
        )
        st.session_state.neville_ver += 1
        st.rerun()
with col_del:
    if st.button("➖ Quitar último punto", key="neville_del", disabled=(len(df_actual) <= 1), use_container_width=True):
        st.session_state.neville_df = df_actual.iloc[:-1].copy()
        st.session_state.neville_ver += 1
        st.rerun()
with col_count:
    st.caption(f"Puntos actuales: **{len(df_actual)}**")

col_eval, col_opt = st.columns([0.6, 0.4], vertical_alignment="bottom")
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar P(x) en un punto (opcional)",
        value="1.3",
        help="Si ingresas un valor x*, la tabla de Neville mostrará los valores numéricos Nᵢ,ⱼ(x*); si lo dejas vacío mostrará los subpolinomios simbólicos.",
        key="neville_x_eval",
    )
with col_opt:
    mostrar_subpols = st.checkbox(
        "Mostrar subpolinomios Nₙ₋₁,ⱼ(x) en la gráfica",
        value=False,
        key="neville_subpols",
    )

calcular = st.button("🚀 Calcular Polinomio de Neville", type="primary", use_container_width=True, key="neville_calc")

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

        if x_eval_str.strip():
            x_eval = float(sp.sympify(x_eval_str.strip()).evalf())
            pol, y_eval, matrix_nev = neville(xs, ys, x_val=x_eval)
        else:
            matrix_nev = matriz_neville(xs, ys)
            pol = neville(xs, ys)

        df_tabla = _construir_df_neville(xs, matrix_nev, x_eval=x_eval)
        fig = _crear_grafica_interactiva(
            pol,
            xs,
            ys,
            matrix_nev,
            x_eval=x_eval,
            y_eval=y_eval,
            mostrar_subpols=mostrar_subpols,
        )
        valido = True
    except Exception as exc:
        error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        st.subheader("Polinomio interpolante obtenido")
        st.latex(f"P_{{{len(xs) - 1}}}(x) = {sp.latex(pol)}")
        st.caption(f"Forma en Python: `{pol}`")

        if x_eval is not None and y_eval is not None:
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$P({x_eval:g}) = {y_eval:.6f}$**")

        col_tabla, col_grafica = st.columns([0.85, 1.15], vertical_alignment="top")
        with col_tabla:
            titulo_tabla = f"Matriz de Neville evaluada en x* = {x_eval:g}" if x_eval is not None else "Matriz simbólica de Neville Nᵢ,ⱼ(x)"
            st.markdown(f"**{titulo_tabla}**")
            st.dataframe(df_tabla, use_container_width=True)

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el polinomio de Neville: {error_msg}")

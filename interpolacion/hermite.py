import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from interpolacion.metodos.metodo_hermite import Hermite, hermite_puntos, H, Hc
from util.submit_funcs import expr_a_html


def _evaluar_vectorizado(expr, x_vals):
    """Evalúa una expresión de SymPy sobre un arreglo NumPy, incluso si es constante."""
    sym_x = sp.Symbol("x")
    func = sp.lambdify(sym_x, expr, "numpy")
    y_vals = func(x_vals)
    if np.ndim(y_vals) == 0:
        return np.full_like(x_vals, float(y_vals), dtype=float)
    return np.asarray(y_vals, dtype=float)


def _crear_grafica_interactiva(pol, xs, ys, dys, expr_orig=None, x_eval=None, y_eval=None, mostrar_tangentes=False):
    """Construye una gráfica Plotly interactiva (sin animación) para Hermite."""
    x_min, x_max = min(xs), max(xs)
    if x_eval is not None:
        x_min = min(x_min, x_eval)
        x_max = max(x_max, x_eval)

    amplitud_x = max(x_max - x_min, 2.0)
    pad_x = 0.2 * amplitud_x
    x_grid = np.linspace(x_min - pad_x, x_max + pad_x, 500)
    y_pol = _evaluar_vectorizado(pol, x_grid)

    fig = go.Figure()
    y_coleccion = [y_pol, np.asarray(ys, dtype=float)]

    # Si proviene de función f(x), dibujar f(x) real para comparar
    if expr_orig is not None:
        y_orig = _evaluar_vectorizado(expr_orig, x_grid)
        y_coleccion.append(y_orig)
        fig.add_trace(go.Scatter(
            x=x_grid,
            y=y_orig,
            mode="lines",
            name="f(x) original",
            line=dict(color="#FF4B4B", width=2, dash="dash"),
        ))

    # Polinomio de Hermite H_{2n+1}(x)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_pol,
        mode="lines",
        name=f"H_{2 * len(xs) - 1}(x) Hermite",
        line=dict(color="#00C0F2", width=2.5),
    ))

    # Segmentos tangentes opcionales en cada nodo mostrando f'(x_i)
    if mostrar_tangentes:
        dx_tan = 0.08 * amplitud_x
        for i, (xi, yi, dyi) in enumerate(zip(xs, ys, dys)):
            xt = np.array([xi - dx_tan, xi + dx_tan])
            yt = yi + dyi * (xt - xi)
            fig.add_trace(go.Scatter(
                x=xt,
                y=yt,
                mode="lines",
                name="Tangentes f'(xᵢ)" if i == 0 else None,
                showlegend=(i == 0),
                line=dict(color="#FFA500", width=2),
            ))

    # Nodos de interpolación
    fig.add_trace(go.Scatter(
        x=xs,
        y=ys,
        mode="markers",
        name="Nodos (xᵢ, f(xᵢ))",
        marker=dict(color="#00F2A9", size=10, line=dict(color="white", width=1)),
        customdata=dys,
        hovertemplate="x: %{x}<br>f(x): %{y}<br>f'(x): %{customdata}<extra></extra>",
    ))

    # Punto evaluado opcional
    if x_eval is not None and y_eval is not None:
        y_coleccion.append(np.asarray([y_eval], dtype=float))
        fig.add_trace(go.Scatter(
            x=[x_eval],
            y=[y_eval],
            mode="markers",
            name="Evaluación H(x*)",
            marker=dict(color="#FFD166", size=11, symbol="diamond"),
            hovertemplate="x*: %{x}<br>H(x*): %{y}<extra></extra>",
        ))

    y_todos = np.concatenate(y_coleccion)
    y_min, y_max = float(np.nanmin(y_todos)), float(np.nanmax(y_todos))
    amplitud_y = max(y_max - y_min, 2.0)
    pad_y = 0.15 * amplitud_y

    titulo = expr_a_html(pol).replace("f(x) =", f"H<sub>{2 * len(xs) - 1}</sub>(x) =")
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
            title="y",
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


st.title("〰️ Interpolación de Hermite")
st.markdown(
    "Construye el polinomio interpolante $H_{2n+1}(x)$ que coincide con los valores $f(x_i)$ y sus primeras derivadas $f'(x_i)$ en cada nodo $x_i$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./interpolacion/docs/hermite.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "hermite_nodos_df" not in st.session_state:
    st.session_state.hermite_nodos_df = pd.DataFrame({"x": [1.0, 1.3, 1.6]})
if "hermite_nodos_ver" not in st.session_state:
    st.session_state.hermite_nodos_ver = 0

if "hermite_tabla_df" not in st.session_state:
    st.session_state.hermite_tabla_df = pd.DataFrame({
        "x": [0.0, 1.0],
        "y": [0.0, 1.0],
        "dy": [0.0, 3.0],
    })
if "hermite_tabla_ver" not in st.session_state:
    st.session_state.hermite_tabla_ver = 0

modo = st.radio(
    "Modo de entrada",
    ["Desde función f(x) y nodos xᵢ", "Desde tabla de puntos (xᵢ, f(xᵢ), f'(xᵢ))"],
    horizontal=True,
    key="hermite_modo",
)

valido = False
error_msg = None
pol = None
expr_orig = None
xs = []
ys = []
dys = []
bases_H = []
bases_Hc = []
x_eval = None
y_eval = None
y_orig_eval = None
fig = None

if modo == "Desde función f(x) y nodos xᵢ":
    funcion_str = st.text_input(
        "Función f(x)",
        value="x**2 * sin(x)",
        help="Sintaxis Python/SymPy, ej: x**2 * sin(x), (2*x**3 + 15*cos(8 - 5*x)) / (exp(2*x - 8) + 7)",
        key="hermite_funcion_str",
    )

    st.subheader("Nodos de interpolación $x_i$")
    st.caption("Edita los nodos, o usa los botones para agregar o quitar nodos.")
    tabla_nodos = st.data_editor(
        st.session_state.hermite_nodos_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={"x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False)},
        key=f"editor_hermite_nodos_{st.session_state.hermite_nodos_ver}",
    )
    df_actual = tabla_nodos.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_count = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar nodo", key="hermite_add_nodo", use_container_width=True):
            nuevo_x = float(df_actual["x"].dropna().iloc[-1]) + 0.3 if not df_actual["x"].dropna().empty else 0.0
            st.session_state.hermite_nodos_df = pd.concat(
                [df_actual, pd.DataFrame({"x": [nuevo_x]})],
                ignore_index=True,
            )
            st.session_state.hermite_nodos_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último nodo", key="hermite_del_nodo", disabled=(len(df_actual) <= 1), use_container_width=True):
            st.session_state.hermite_nodos_df = df_actual.iloc[:-1].copy()
            st.session_state.hermite_nodos_ver += 1
            st.rerun()
    with col_count:
        st.caption(f"Nodos actuales: **{len(df_actual)}**")

else:
    st.subheader("Puntos y derivadas $(x_i, f(x_i), f'(x_i))$")
    st.caption("Edita las celdas, o usa los botones para agregar o quitar puntos.")
    tabla_pts = st.data_editor(
        st.session_state.hermite_tabla_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("f(xᵢ)", format="%.6g", required=False),
            "dy": st.column_config.NumberColumn("f'(xᵢ)", format="%.6g", required=False),
        },
        key=f"editor_hermite_tabla_{st.session_state.hermite_tabla_ver}",
    )
    df_actual = tabla_pts.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_count = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar punto", key="hermite_add_pt", use_container_width=True):
            nuevo_x = float(df_actual["x"].dropna().iloc[-1]) + 1.0 if not df_actual["x"].dropna().empty else 0.0
            st.session_state.hermite_tabla_df = pd.concat(
                [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0], "dy": [0.0]})],
                ignore_index=True,
            )
            st.session_state.hermite_tabla_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último punto", key="hermite_del_pt", disabled=(len(df_actual) <= 1), use_container_width=True):
            st.session_state.hermite_tabla_df = df_actual.iloc[:-1].copy()
            st.session_state.hermite_tabla_ver += 1
            st.rerun()
    with col_count:
        st.caption(f"Puntos actuales: **{len(df_actual)}**")

col_eval, col_opt = st.columns([0.6, 0.4], vertical_alignment="bottom")
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar H(x) en un punto (opcional)",
        value="",
        help="Deja vacío si solo deseas obtener el polinomio; ej: 1.2",
        key="hermite_x_eval",
    )
with col_opt:
    mostrar_tangentes = st.checkbox(
        "Mostrar rectas tangentes en los nodos",
        value=True,
        key="hermite_tangentes",
    )

calcular = st.button("🚀 Calcular Polinomio de Hermite", type="primary", use_container_width=True, key="hermite_calc")

if calcular:
    try:
        if df_actual.empty:
            raise ValueError("Debes ingresar al menos un nodo.")

        sym_x = sp.Symbol("x")
        if modo == "Desde función f(x) y nodos xᵢ":
            if df_actual["x"].isna().any():
                raise ValueError("Todos los nodos deben tener un valor numérico en xᵢ.")
            xs = [float(v) for v in df_actual["x"].tolist()]
            if len(set(xs)) != len(xs):
                raise ValueError("Los nodos xᵢ deben ser distintos entre sí.")

            expr_orig = sp.sympify(funcion_str)
            dexpr_orig = sp.diff(expr_orig, sym_x)
            ys = [float(sp.N(expr_orig.subs(sym_x, xi))) for xi in xs]
            dys = [float(sp.N(dexpr_orig.subs(sym_x, xi))) for xi in xs]

            f_herm = lambda val: expr_orig.subs(sym_x, val) if isinstance(val, sp.Basic) else float(sp.N(expr_orig.subs(sym_x, val)))
            pol = Hermite(f_herm, xs)
        else:
            if df_actual["x"].isna().any() or df_actual["y"].isna().any() or df_actual["dy"].isna().any():
                raise ValueError("Todas las filas usadas deben tener valores válidos en xᵢ, f(xᵢ) y f'(xᵢ).")
            xs = [float(v) for v in df_actual["x"].tolist()]
            ys = [float(v) for v in df_actual["y"].tolist()]
            dys = [float(v) for v in df_actual["dy"].tolist()]
            if len(set(xs)) != len(xs):
                raise ValueError("Los nodos xᵢ deben ser distintos entre sí.")
            pol = hermite_puntos(xs, ys, dys)

        n = len(xs)
        bases_H = [sp.simplify(H(n, j, xs)) for j in range(n)]
        bases_Hc = [sp.simplify(Hc(n, j, xs)) for j in range(n)]

        if x_eval_str.strip():
            x_eval = float(sp.sympify(x_eval_str.strip()).evalf())
            y_eval = float(sp.N(pol.subs(sym_x, x_eval)))
            if expr_orig is not None:
                y_orig_eval = float(sp.N(expr_orig.subs(sym_x, x_eval)))

        fig = _crear_grafica_interactiva(
            pol,
            xs,
            ys,
            dys,
            expr_orig=expr_orig,
            x_eval=x_eval,
            y_eval=y_eval,
            mostrar_tangentes=mostrar_tangentes,
        )
        valido = True
    except Exception as exc:
        error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        grado = 2 * len(xs) - 1
        st.subheader("Polinomio de Hermite obtenido")
        st.latex(f"H_{{{grado}}}(x) = {sp.latex(pol)}")
        st.caption(f"Forma en Python: `{pol}`")

        if x_eval is not None and y_eval is not None:
            if y_orig_eval is not None:
                err_abs = abs(y_orig_eval - y_eval)
                st.success(
                    f"En $x^* = {x_eval:g}$: **$H({x_eval:g}) = {y_eval:.6f}$** · "
                    f"$f({x_eval:g}) = {y_orig_eval:.6f}$ · Error absoluto: `{err_abs:.2e}`"
                )
            else:
                st.success(f"Evaluación en $x^* = {x_eval:g}$: **$H({x_eval:g}) = {y_eval:.6f}$**")

        col_info, col_grafica = st.columns([0.8, 1.2], vertical_alignment="top")
        with col_info:
            st.markdown("**Datos en los nodos**")
            st.dataframe(pd.DataFrame({"xᵢ": xs, "f(xᵢ)": ys, "f'(xᵢ)": dys}), use_container_width=True)

            with st.expander("🧩 Ver polinomios base Hₙ,ⱼ(x) y Ĥₙ,ⱼ(x)"):
                n_idx = len(xs) - 1
                for j, (hj, hcj) in enumerate(zip(bases_H, bases_Hc)):
                    st.latex(f"H_{{{n_idx}, {j}}}(x) = {sp.latex(hj)}, \\qquad \\hat{{H}}_{{{n_idx}, {j}}}(x) = {sp.latex(hcj)}")

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el polinomio de Hermite: {error_msg}")

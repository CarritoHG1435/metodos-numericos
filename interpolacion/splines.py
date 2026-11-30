import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from interpolacion.metodos.metodo_splines import splines


def _extraer_tramos(df):
    """Construye la lista de tramos cúbicos a partir del DataFrame devuelto por splines()."""
    tramos = []
    xs = df["x"].tolist()
    as_ = df["a"].tolist()
    bs = df["b"].tolist()
    cs = df["c"].tolist()
    ds = df["d"].tolist()
    for i in range(len(xs) - 1):
        tramos.append({
            "x0": float(xs[i]),
            "x1": float(xs[i + 1]),
            "a": float(as_[i]),
            "b": float(bs[i]),
            "c": float(cs[i]),
            "d": float(ds[i]),
        })
    return tramos


def _evaluar_spline(tramos, x_val):
    """Evalúa el spline en un valor escalar x_val usando el tramo correspondiente."""
    x_val = float(x_val)
    for idx, tr in enumerate(tramos):
        if tr["x0"] <= x_val <= tr["x1"] or idx == len(tramos) - 1 or (idx == 0 and x_val < tr["x0"]):
            dx = x_val - tr["x0"]
            return tr["a"] + tr["b"] * dx + tr["c"] * (dx ** 2) + tr["d"] * (dx ** 3)
    return 0.0


def _preparar_tabla_display(df):
    """Evita mezclar float y 'N/A' en st.dataframe convirtiendo columnas mixtas a texto."""
    df_display = df.copy()
    for col in ["b", "d"]:
        df_display[col] = df_display[col].apply(lambda v: v if isinstance(v, str) else f"{float(v):.6f}")
    return df_display


def _formatear_tramo_latex(idx, tr):
    """Construye la expresión LaTeX de S_idx(x) en potencias de (x - x0)."""
    x0 = tr["x0"]
    desplaz = f"(x - {x0:g})" if x0 > 0 else (f"(x + {abs(x0):g})" if x0 < 0 else "x")
    partes = [f"{tr['a']:.6g}"]
    for coef, pot in [(tr["b"], desplaz), (tr["c"], f"{desplaz}^2"), (tr["d"], f"{desplaz}^3")]:
        if abs(coef) < 1e-12:
            continue
        signo = "+" if coef >= 0 else "-"
        partes.append(f"{signo} {abs(coef):.6g}{pot}")
    return f"S_{{{idx}}}(x) = " + " ".join(partes) + f" \\quad \\text{{para }} x \\in [{tr['x0']:g},\\, {tr['x1']:g}]"


def _crear_grafica_interactiva(tramos, xs, ys, x_eval=None, y_eval=None):
    """Construye una gráfica Plotly interactiva (sin animación) para los tramos del spline."""
    fig = go.Figure()
    y_coleccion = [np.asarray(ys, dtype=float)]

    colores = ["#00C0F2", "#8038FF", "#FF9F1C", "#2EC4B6", "#E71D36", "#A8DADC"]
    for idx, tr in enumerate(tramos):
        x_seg = np.linspace(tr["x0"], tr["x1"], 120)
        dx = x_seg - tr["x0"]
        y_seg = tr["a"] + tr["b"] * dx + tr["c"] * (dx ** 2) + tr["d"] * (dx ** 3)
        y_coleccion.append(y_seg)

        fig.add_trace(go.Scatter(
            x=x_seg,
            y=y_seg,
            mode="lines",
            name=f"S_{idx}(x) [{tr['x0']:g}, {tr['x1']:g}]",
            line=dict(color=colores[idx % len(colores)], width=2.8),
        ))

    # Puntos originales (x_i, y_i)
    fig.add_trace(go.Scatter(
        x=xs,
        y=ys,
        mode="markers",
        name="Nodos (xᵢ, yᵢ)",
        marker=dict(color="#00F2A9", size=10, line=dict(color="white", width=1)),
        hovertemplate="x: %{x}<br>y: %{y}<extra></extra>",
    ))

    # Punto evaluado opcional (x*, S(x*))
    if x_eval is not None and y_eval is not None:
        y_coleccion.append(np.asarray([y_eval], dtype=float))
        fig.add_trace(go.Scatter(
            x=[x_eval],
            y=[y_eval],
            mode="markers",
            name="Evaluación S(x*)",
            marker=dict(color="#FF4B4B", size=11, symbol="diamond"),
            hovertemplate="x*: %{x}<br>S(x*): %{y}<extra></extra>",
        ))

    x_min, x_max = min(xs), max(xs)
    if x_eval is not None:
        x_min = min(x_min, x_eval)
        x_max = max(x_max, x_eval)
    pad_x = 0.1 * max(x_max - x_min, 2.0)

    y_todos = np.concatenate(y_coleccion)
    y_min, y_max = float(np.nanmin(y_todos)), float(np.nanmax(y_todos))
    pad_y = 0.15 * max(y_max - y_min, 2.0)

    fig.update_layout(
        title=dict(text="<i>Interpolación por Splines Cúbicos</i>", font=dict(color="white", size=18), x=0.5, xanchor="center"),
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
            title="S(x)",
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


st.title("〰️ Interpolación por Splines Cúbicos")
st.markdown(
    "Construye una curva suave por tramos usando polinomios de tercer grado $S_j(x)$ sobre cada subintervalo $[x_j, x_{j+1}]$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./interpolacion/docs/splines.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "splines_df" not in st.session_state:
    st.session_state.splines_df = pd.DataFrame({
        "x": [1.0, 1.5, 2.4, 3.2, 4.0, 4.5, 6.0, 6.7],
        "y": [-2.0, 1.0, 4.0, 2.0, -1.0, 3.0, 5.0, 2.0],
    })
if "splines_ver" not in st.session_state:
    st.session_state.splines_ver = 0

valido = False
error_msg = None
df_tramos = None
tramos = []
xs = []
ys = []
x_eval = None
y_eval = None
fig = None

st.subheader("Puntos de interpolación $(x_i, y_i)$")
st.caption("Edita las celdas, usa los botones para agregar o quitar puntos (mínimo 2), o selecciona filas en la tabla para eliminarlas.")

tabla_editada = st.data_editor(
    st.session_state.splines_df,
    num_rows="dynamic",
    use_container_width=True,
    column_config={
        "x": st.column_config.NumberColumn("x", format="%.6g", required=False),
        "y": st.column_config.NumberColumn("y = f(x)", format="%.6g", required=False),
    },
    key=f"editor_splines_{st.session_state.splines_ver}",
)

df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)
col_add, col_del, col_count = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
with col_add:
    if st.button("➕ Agregar punto", key="splines_add", use_container_width=True):
        nuevo_x = float(df_actual["x"].dropna().iloc[-1]) + 1.0 if not df_actual["x"].dropna().empty else 0.0
        st.session_state.splines_df = pd.concat(
            [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0]})],
            ignore_index=True,
        )
        st.session_state.splines_ver += 1
        st.rerun()
with col_del:
    if st.button("➖ Quitar último punto", key="splines_del", disabled=(len(df_actual) <= 2), use_container_width=True):
        st.session_state.splines_df = df_actual.iloc[:-1].copy()
        st.session_state.splines_ver += 1
        st.rerun()
with col_count:
    st.caption(f"Puntos actuales: **{len(df_actual)}**")

col_tipo, col_eval = st.columns([0.55, 0.45], vertical_alignment="bottom")
with col_tipo:
    tipo_frontera = st.radio(
        "Condición de frontera",
        ["Natural (S''(x₀) = S''(xₙ) = 0)", "Sujeto (S'(x₀), S'(xₙ) conocidas)"],
        horizontal=True,
        key="splines_frontera",
    )
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar S(x) en un punto (opcional)",
        value="",
        help="Ej: 2.0",
        key="splines_x_eval",
    )

dy0, dyn = 0.0, 0.0
tipo_clave = "natural"
if tipo_frontera.startswith("Sujeto"):
    tipo_clave = "sujeto"
    c_dy0, c_dyn = st.columns(2)
    with c_dy0:
        dy0 = st.number_input("Derivada en el extremo inicial $S'(x_0)$", value=0.0, key="splines_dy0")
    with c_dyn:
        dyn = st.number_input("Derivada en el extremo final $S'(x_n)$", value=0.0, key="splines_dyn")

calcular = st.button("🚀 Calcular Spline Cúbico", type="primary", use_container_width=True, key="splines_calc")

if calcular:
    try:
        df_limpio = df_actual
        if len(df_limpio) < 2:
            raise ValueError("Debes ingresar al menos 2 puntos (x, y).")
        if df_limpio["x"].isna().any() or df_limpio["y"].isna().any():
            raise ValueError("Todas las filas usadas deben tener valores válidos en x y en y.")

        xs = [float(v) for v in df_limpio["x"].tolist()]
        ys = [float(v) for v in df_limpio["y"].tolist()]
        puntos = list(zip(xs, ys))

        df_raw = splines(puntos, tipo=tipo_clave, dy0=dy0, dyn=dyn)
        tramos = _extraer_tramos(df_raw)
        df_tramos = _preparar_tabla_display(df_raw)

        xs = [float(v) for v in df_raw["x"].tolist()]
        ys = [float(v) for v in df_raw["a"].tolist()]

        if x_eval_str.strip():
            x_eval = float(sp.sympify(x_eval_str.strip()).evalf())
            y_eval = _evaluar_spline(tramos, x_eval)

        fig = _crear_grafica_interactiva(tramos, xs, ys, x_eval=x_eval, y_eval=y_eval)
        valido = True
    except Exception as exc:
        error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        if x_eval is not None and y_eval is not None:
            fuera = x_eval < xs[0] or x_eval > xs[-1]
            aviso = " *(extrapolación fuera de $[x_0, x_n]$)*" if fuera else ""
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$S({x_eval:g}) = {y_eval:.6f}$**{aviso}")

        col_tabla, col_grafica = st.columns([0.85, 1.15], vertical_alignment="top")
        with col_tabla:
            st.subheader("Coeficientes por tramo")
            st.dataframe(df_tramos, use_container_width=True)

            with st.expander("🧩 Ver ecuaciones Sⱼ(x) por tramo", expanded=True):
                for idx, tr in enumerate(tramos):
                    st.latex(_formatear_tramo_latex(idx, tr))

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular el spline cúbico: {error_msg}")

import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from di_numerica.integracion.metodos.metodo_trapecio import (
    MAX_BLOQUES_SIMBOLICOS,
    evaluar_lagrange_num,
    integral_referencia,
    trapecio,
    trapecio_tabla,
)
from util.submit_funcs import a_lambda, expr_a_html


def _redondear_expr(expr, decimales=6):
    """Redondea los coeficientes flotantes de una expresión SymPy para una presentación limpia."""
    reemplazos = {
        atom: sp.Float(round(float(atom), decimales))
        for atom in expr.atoms(sp.Float)
    }
    return sp.expand(expr.xreplace(reemplazos))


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


def _crear_grafica_trapecio(res, f=None, expr=None):
    """Grafica f(x) (opcional), los polinomios lineales P1(x) de Lagrange y los trapecios sombreados."""
    a, b = res["a"], res["b"]
    pad_x = max(0.08 * (b - a), 0.1)
    fig = go.Figure()

    y_refs = [res["ys"]]

    # 1. Bloques de Lagrange P1(x) con área sombreada por trapecio
    colores_linea = ["#00C0F2", "#2EC4B6"]
    colores_relleno = ["rgba(0, 192, 242, 0.26)", "rgba(46, 196, 182, 0.24)"]

    for idx, bloque in enumerate(res["bloques"]):
        sx = bloque["nodos_x"]
        sy = bloque["nodos_y"]
        x_seg = np.linspace(sx[0], sx[1], 40)
        y_seg = evaluar_lagrange_num(sx, sy, x_seg)
        y_refs.append(y_seg)

        color_l = colores_linea[idx % 2]
        color_r = colores_relleno[idx % 2]
        nombre_traza = (
            "P₁(x) Lagrange (trapecio)"
            if not res["es_compuesta"]
            else ("P₁(x) Lagrange (trapecios)" if idx == 0 else None)
        )

        fig.add_trace(go.Scatter(
            x=x_seg,
            y=y_seg,
            mode="lines",
            fill="tozeroy",
            fillcolor=color_r,
            name=nombre_traza,
            showlegend=(idx == 0),
            line=dict(color=color_l, width=2.4),
            hovertemplate=(
                f"Bloque {bloque['etiqueta']} [{sx[0]:g}, {sx[1]:g}]<br>"
                f"x: %{{x:.5g}}<br>P₁(x): %{{y:.5g}}<br>"
                f"Área parcial: {bloque['area']:.6f}<extra></extra>"
            ),
        ))

    # 2. Líneas verticales divisorias de cada subintervalo
    xs_v, ys_v = [], []
    for xi, yi in zip(res["xs"], res["ys"]):
        xs_v.extend([xi, xi, None])
        ys_v.extend([0.0, yi, None])
    fig.add_trace(go.Scatter(
        x=xs_v,
        y=ys_v,
        mode="lines",
        name="Partición xᵢ",
        line=dict(color="rgba(255, 255, 255, 0.45)", width=1.1, dash="dot"),
        hoverinfo="skip",
    ))

    # 3. Función original f(x) si proviene de modo función
    if f is not None:
        x_grid = np.linspace(a - pad_x, b + pad_x, 500)
        y_f = _evaluar_vectorizado(f, x_grid)
        y_refs.append(y_f)
        fig.add_trace(go.Scatter(
            x=x_grid,
            y=y_f,
            mode="lines",
            name="f(x) original",
            line=dict(color="#FF4B4B", width=2.5),
        ))

    # 4. Nodos de evaluación (x_i, f(x_i))
    fig.add_trace(go.Scatter(
        x=res["xs"],
        y=res["ys"],
        mode="markers",
        name="Nodos (xᵢ, f(xᵢ))",
        marker=dict(color="#00F2A9", size=8 if res["n"] > 12 else 10, line=dict(color="white", width=1)),
        customdata=list(zip(range(len(res["xs"])), res["pesos"])),
        hovertemplate="x<sub>%{customdata[0]}</sub> = %{x:.6g}<br>f(x) = %{y:.6g}<br>Peso = %{customdata[1]}<extra></extra>",
    ))

    modo_txt = f"Compuesta (n = {res['n']})" if res["es_compuesta"] else "Simple (n = 1)"
    if expr is not None:
        titulo = f"{expr_a_html(expr)}  —  <i>Trapecio {modo_txt}</i>"
    else:
        titulo = f"<i>Regla del Trapecio {modo_txt} — Polinomios P<sub>1</sub>(x)</i>"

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


st.title("🧱 Integración Numérica — Regla del Trapecio")
st.markdown(
    "Aproxima $\\int_a^b f(x)\\,dx$ integrando el **polinomio interpolante de Lagrange de grado 1** $P_1(x)$ "
    "en versión **simple** ($n = 1$) o **compuesta** ($n$ subintervalos iguales)."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/trapecio.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "trapecio_df" not in st.session_state:
    xs_init = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    st.session_state.trapecio_df = pd.DataFrame({
        "x": xs_init,
        "y": [round(float(np.sin(2.0 * v) + 1.5), 6) for v in xs_init],
    })
if "trapecio_ver" not in st.session_state:
    st.session_state.trapecio_ver = 0

modo = st.radio(
    "Modo de entrada",
    ["Desde función f(x) e intervalo [a, b]", "Desde tabla de puntos igualmente espaciados (xᵢ, f(xᵢ))"],
    horizontal=True,
    key="trap_modo",
)

valido = False
error_msg = None
res = None
expr = None
ref_exacta = None
fig = None

if modo == "Desde función f(x) e intervalo [a, b]":
    funcion_str = st.text_input(
        "Función f(x)",
        value="sin(2*x) + 1.5",
        help="Usa sintaxis Python/SymPy, ej: sin(x), exp(-x**2), sin(2*x) + 1.5",
        key="trap_func",
    )

    variante = st.radio(
        "Versión del método",
        ["Compuesta (n subintervalos)", "Simple (n = 1 trapecio)"],
        horizontal=True,
        key="trap_variante",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Límite inferior (a)", value=0.0, format="%.6g", key="trap_a")
    with col2:
        b = st.number_input("Límite superior (b)", value=3.0, format="%.6g", key="trap_b")
    with col3:
        if variante.startswith("Simple"):
            n = 1
            st.number_input("Subintervalos (n)", value=1, min_value=1, max_value=1, disabled=True, key="trap_n_simple")
        else:
            n = int(st.number_input("Subintervalos (n ≥ 1)", value=6, min_value=1, step=1, key="trap_n_comp"))

    calcular = st.button("🚀 Calcular Integral (Trapecio)", type="primary", use_container_width=True, key="trap_calc_fn")

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = trapecio(f, a, b, n=n)
            ref_exacta = integral_referencia(f, a, b)
            fig = _crear_grafica_trapecio(res, f=f, expr=expr)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

else:
    st.subheader("Tabla de puntos igualmente espaciados $(x_i, f(x_i))$")
    st.caption(
        "Ingresa al menos 2 puntos con paso constante h. Con 2 puntos se aplica Trapecio Simple; "
        "con 3 o más puntos se aplica automáticamente Trapecio Compuesto."
    )

    tabla_editada = st.data_editor(
        st.session_state.trapecio_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("f(xᵢ)", format="%.6g", required=False),
        },
        key=f"editor_trap_{st.session_state.trapecio_ver}",
    )
    df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_info_cnt = st.columns([0.28, 0.28, 0.44], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar punto", key="trap_add", use_container_width=True):
            xs_validos = df_actual["x"].dropna().tolist()
            if len(xs_validos) >= 2:
                paso = float(xs_validos[-1]) - float(xs_validos[-2])
                nuevo_x = round(float(xs_validos[-1]) + (paso if paso > 0 else 0.5), 6)
            elif len(xs_validos) == 1:
                nuevo_x = round(float(xs_validos[-1]) + 0.5, 6)
            else:
                nuevo_x = 0.0
            st.session_state.trapecio_df = pd.concat(
                [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0]})],
                ignore_index=True,
            )
            st.session_state.trapecio_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último punto", key="trap_del", disabled=(len(df_actual) <= 2), use_container_width=True):
            st.session_state.trapecio_df = df_actual.iloc[:-1].copy()
            st.session_state.trapecio_ver += 1
            st.rerun()
    with col_info_cnt:
        n_tab = max(len(df_actual) - 1, 0)
        etiqueta_v = "Simple" if n_tab == 1 else f"Compuesta ({n_tab} subintervalos)"
        st.caption(f"Puntos: **{len(df_actual)}** · $n = {n_tab}$ ({etiqueta_v})")

    calcular = st.button("🚀 Calcular Integral desde Tabla (Trapecio)", type="primary", use_container_width=True, key="trap_calc_tab")

    if calcular:
        try:
            if len(df_actual) < 2:
                raise ValueError("Debes ingresar al menos 2 puntos (x, f(x)).")
            if df_actual["x"].isna().any() or df_actual["y"].isna().any():
                raise ValueError("Todas las filas usadas deben tener valores numéricos en xᵢ y f(xᵢ).")
            xs = [float(v) for v in df_actual["x"].tolist()]
            ys = [float(v) for v in df_actual["y"].tolist()]
            res = trapecio_tabla(xs, ys)
            fig = _crear_grafica_trapecio(res)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Integral aproximada", f"{res['integral']:.6f}")
        if ref_exacta is not None:
            err_abs = abs(ref_exacta - res["integral"])
            err_rel = (err_abs / abs(ref_exacta) * 100.0) if abs(ref_exacta) > 1e-15 else 0.0
            c2.metric("Valor exacto (ref.)", f"{ref_exacta:.6f}")
            c3.metric("Error absoluto", f"{err_abs:.2e}")
            c4.metric("Error relativo", f"{err_rel:.4f}%")
        else:
            c2.metric("Paso h", f"{res['h']:.6g}")
            c3.metric("Subintervalos n", f"{res['n']}")
            c4.metric("Versión", "Compuesta" if res["es_compuesta"] else "Simple")

        if res["es_compuesta"]:
            st.latex(
                rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
                rf"\frac{{h}}{{2}}\left[f_0 + 2\sum_{{i=1}}^{{{res['n'] - 1}}} f_i + f_{{{res['n']}}}\right] = {res['integral']:.6f}"
                rf"\qquad \left(h = {res['h']:.6g},\; n = {res['n']}\right)"
            )
        else:
            st.latex(
                rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
                rf"\frac{{h}}{{2}}\bigl[f_0 + f_1\bigr] = {res['integral']:.6f}"
                rf"\qquad \left(h = {res['h']:.6g}\right)"
            )

        col_info, col_grafica = st.columns([0.82, 1.18], vertical_alignment="top")
        with col_info:
            tab_bloques, tab_nodos = st.tabs(["Desglose por trapecio", "Nodos y pesos"])
            with tab_bloques:
                st.dataframe(res["df_bloques"], use_container_width=True, hide_index=True)
            with tab_nodos:
                st.dataframe(res["df_nodos"], use_container_width=True, hide_index=True)

            with st.expander("🧩 Polinomios interpolantes de Lagrange P₁(x)", expanded=(not res["es_compuesta"])):
                if res["num_bloques"] <= MAX_BLOQUES_SIMBOLICOS:
                    for bq in res["bloques"]:
                        pol_clean = _redondear_expr(bq["polinomio"])
                        st.markdown(f"**Bloque ${bq['etiqueta']}$** en $[{bq['x_inicio']:g}, {bq['x_fin']:g}]$:")
                        st.latex(
                            f"P_1(x) = {sp.latex(pol_clean)} \\implies "
                            f"\\int_{{{bq['x_inicio']:g}}}^{{{bq['x_fin']:g}}} P_1(x)\\,dx = {bq['area']:.6f}"
                        )
                else:
                    st.info(
                        f"Se muestran directamente las áreas de los {res['num_bloques']} trapecios en la tabla y gráfica "
                        f"(la expansión simbólica en LaTeX se muestra cuando $n \\le {MAX_BLOQUES_SIMBOLICOS}$)."
                    )

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular la Regla del Trapecio: {error_msg}")

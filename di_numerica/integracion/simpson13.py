import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from di_numerica.integracion.metodos.metodo_simpson13 import (
    MAX_BLOQUES_SIMBOLICOS,
    evaluar_lagrange_num,
    integral_referencia,
    simpson13,
    simpson13_tabla,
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


def _crear_grafica_simpson13(res, f=None, expr=None):
    """Grafica f(x) (opcional), las parábolas P2(x) de Lagrange por bloque y el área sombreada."""
    a, b = res["a"], res["b"]
    pad_x = max(0.08 * (b - a), 0.1)
    fig = go.Figure()

    y_refs = [res["ys"]]

    # 1. Bloques parabólicos de Lagrange P2(x) con área sombreada
    colores_linea = ["#00C0F2", "#2EC4B6"]
    colores_relleno = ["rgba(0, 192, 242, 0.26)", "rgba(46, 196, 182, 0.24)"]

    for idx, bloque in enumerate(res["bloques"]):
        sx = bloque["nodos_x"]
        sy = bloque["nodos_y"]
        x_seg = np.linspace(sx[0], sx[-1], 80)
        y_seg = evaluar_lagrange_num(sx, sy, x_seg)
        y_refs.append(y_seg)

        color_l = colores_linea[idx % 2]
        color_r = colores_relleno[idx % 2]
        nombre_traza = (
            "P₂(x) Lagrange (parábola)"
            if not res["es_compuesta"]
            else ("P₂(x) Lagrange (parábolas)" if idx == 0 else None)
        )

        fig.add_trace(go.Scatter(
            x=x_seg,
            y=y_seg,
            mode="lines",
            fill="tozeroy",
            fillcolor=color_r,
            name=nombre_traza,
            showlegend=(idx == 0),
            line=dict(color=color_l, width=2.5),
            hovertemplate=(
                f"Bloque {bloque['etiqueta']} [{sx[0]:g}, {sx[-1]:g}]<br>"
                f"x: %{{x:.5g}}<br>P₂(x): %{{y:.5g}}<br>"
                f"Área parcial: {bloque['area']:.6f}<extra></extra>"
            ),
        ))

    # 2. Divisiones verticales en los extremos de cada bloque parabólico (índices pares)
    xs_v, ys_v = [], []
    for i in range(0, len(res["xs"]), 2):
        xi, yi = res["xs"][i], res["ys"][i]
        xs_v.extend([xi, xi, None])
        ys_v.extend([0.0, yi, None])
    fig.add_trace(go.Scatter(
        x=xs_v,
        y=ys_v,
        mode="lines",
        name="Fronteras de bloque (x₂ⱼ)",
        line=dict(color="rgba(255, 255, 255, 0.55)", width=1.2, dash="dot"),
        hoverinfo="skip",
    ))

    # 3. Función original f(x)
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

    modo_txt = f"Compuesta (n = {res['n']}, k = {res['num_bloques']})" if res["es_compuesta"] else "Simple (n = 2)"
    if expr is not None:
        titulo = f"{expr_a_html(expr)}  —  <i>Simpson 1/3 {modo_txt}</i>"
    else:
        titulo = f"<i>Regla de Simpson 1/3 {modo_txt} — Parábolas P<sub>2</sub>(x)</i>"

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


st.title("🧱 Integración Numérica — Regla de Simpson 1/3")
st.markdown(
    "Aproxima $\\int_a^b f(x)\\,dx$ integrando **parábolas interpolantes de Lagrange** $P_2(x)$ cada 3 nodos, "
    "en versión **simple** ($n = 2$) o **compuesta** ($n = 2k$ par), con precisión $O(h^4)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/simpson13.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "simp13_df" not in st.session_state:
    xs_init = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    st.session_state.simp13_df = pd.DataFrame({
        "x": xs_init,
        "y": [round(float(np.sin(2.0 * v) + 1.5), 6) for v in xs_init],
    })
if "simp13_ver" not in st.session_state:
    st.session_state.simp13_ver = 0

modo = st.radio(
    "Modo de entrada",
    ["Desde función f(x) e intervalo [a, b]", "Desde tabla de puntos igualmente espaciados (xᵢ, f(xᵢ))"],
    horizontal=True,
    key="simp13_modo",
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
        key="simp13_func",
    )

    variante = st.radio(
        "Versión del método",
        ["Compuesta (n = 2k subintervalos pares)", "Simple (n = 2, una parábola)"],
        horizontal=True,
        key="simp13_variante",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Límite inferior (a)", value=0.0, format="%.6g", key="simp13_a")
    with col2:
        b = st.number_input("Límite superior (b)", value=3.0, format="%.6g", key="simp13_b")
    with col3:
        if variante.startswith("Simple"):
            n = 2
            st.number_input("Subintervalos (n = 2)", value=2, min_value=2, max_value=2, disabled=True, key="simp13_n_simple")
        else:
            n = int(st.number_input("Subintervalos pares (n = 2k)", value=6, min_value=2, step=2, key="simp13_n_comp"))

    calcular = st.button("🚀 Calcular Integral (Simpson 1/3)", type="primary", use_container_width=True, key="simp13_calc_fn")

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = simpson13(f, a, b, n=n)
            ref_exacta = integral_referencia(f, a, b)
            fig = _crear_grafica_simpson13(res, f=f, expr=expr)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

else:
    st.subheader("Tabla de puntos igualmente espaciados $(x_i, f(x_i))$")
    st.caption(
        "Simpson 1/3 requiere un número PAR de subintervalos (3, 5, 7, ... puntos). "
        "Con 3 puntos se aplica Simpson 1/3 Simple; con 5 o más puntos impares se aplica Compuesta."
    )

    tabla_editada = st.data_editor(
        st.session_state.simp13_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("f(xᵢ)", format="%.6g", required=False),
        },
        key=f"editor_simp13_{st.session_state.simp13_ver}",
    )
    df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_info_cnt = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar bloque (+2 puntos)", key="simp13_add", use_container_width=True):
            xs_validos = df_actual["x"].dropna().tolist()
            if len(xs_validos) >= 2:
                paso = float(xs_validos[-1]) - float(xs_validos[-2])
                paso = paso if paso > 0 else 0.5
                base = float(xs_validos[-1])
            elif len(xs_validos) == 1:
                paso = 0.5
                base = float(xs_validos[-1])
            else:
                paso = 0.5
                base = -0.5
            nuevos = pd.DataFrame({
                "x": [round(base + paso, 6), round(base + 2.0 * paso, 6)],
                "y": [0.0, 0.0],
            })
            st.session_state.simp13_df = pd.concat([df_actual, nuevos], ignore_index=True)
            st.session_state.simp13_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último bloque (-2 pts)", key="simp13_del", disabled=(len(df_actual) <= 3), use_container_width=True):
            quitar = 2 if len(df_actual) >= 5 else 1
            st.session_state.simp13_df = df_actual.iloc[:-quitar].copy()
            st.session_state.simp13_ver += 1
            st.rerun()
    with col_info_cnt:
        n_tab = max(len(df_actual) - 1, 0)
        estado = (
            "Simple (1 parábola)"
            if n_tab == 2
            else (f"Compuesta ({n_tab // 2} parábolas)" if (n_tab >= 2 and n_tab % 2 == 0) else "⚠️ n debe ser par ≥ 2")
        )
        st.caption(f"Puntos: **{len(df_actual)}** · $n = {n_tab}$ · {estado}")

    calcular = st.button("🚀 Calcular Integral desde Tabla (Simpson 1/3)", type="primary", use_container_width=True, key="simp13_calc_tab")

    if calcular:
        try:
            if len(df_actual) < 3:
                raise ValueError("Debes ingresar al menos 3 puntos (n = 2 subintervalos).")
            if df_actual["x"].isna().any() or df_actual["y"].isna().any():
                raise ValueError("Todas las filas usadas deben tener valores numéricos en xᵢ y f(xᵢ).")
            xs = [float(v) for v in df_actual["x"].tolist()]
            ys = [float(v) for v in df_actual["y"].tolist()]
            res = simpson13_tabla(xs, ys)
            fig = _crear_grafica_simpson13(res)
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
            c4.metric("Bloques parabólicos k", f"{res['num_bloques']}")

        if res["es_compuesta"]:
            k = res["num_bloques"]
            st.latex(
                rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
                rf"\frac{{h}}{{3}}\left[f_0 + 2\sum_{{j=1}}^{{{k - 1}}} f_{{2j}} + 4\sum_{{j=1}}^{{{k}}} f_{{2j-1}} + f_{{{res['n']}}}\right] = {res['integral']:.6f}"
                rf"\qquad \left(h = {res['h']:.6g},\; n = {res['n']},\; k = {k}\right)"
            )
        else:
            st.latex(
                rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
                rf"\frac{{h}}{{3}}\bigl[f_0 + 4f_1 + f_2\bigr] = {res['integral']:.6f}"
                rf"\qquad \left(h = {res['h']:.6g}\right)"
            )

        col_info, col_grafica = st.columns([0.82, 1.18], vertical_alignment="top")
        with col_info:
            tab_bloques, tab_nodos = st.tabs(["Desglose por bloque S₂ⱼ", "Nodos y pesos"])
            with tab_bloques:
                st.dataframe(res["df_bloques"], use_container_width=True, hide_index=True)
            with tab_nodos:
                st.dataframe(res["df_nodos"], use_container_width=True, hide_index=True)

            with st.expander("🧩 Polinomios interpolantes de Lagrange P₂(x)", expanded=(not res["es_compuesta"])):
                if res["num_bloques"] <= MAX_BLOQUES_SIMBOLICOS:
                    for bq in res["bloques"]:
                        pol_clean = _redondear_expr(bq["polinomio"])
                        st.markdown(f"**Bloque ${bq['etiqueta']}$** en $[{bq['x_inicio']:g}, {bq['x_fin']:g}]$:")
                        st.latex(
                            f"P_2(x) = {sp.latex(pol_clean)} \\implies "
                            f"\\int_{{{bq['x_inicio']:g}}}^{{{bq['x_fin']:g}}} P_2(x)\\,dx = {bq['area']:.6f}"
                        )
                else:
                    st.info(
                        f"Se muestran las áreas de los {res['num_bloques']} bloques parabólicos en la tabla y gráfica "
                        f"(la expansión simbólica en LaTeX se muestra cuando $k \\le {MAX_BLOQUES_SIMBOLICOS}$)."
                    )

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular la Regla de Simpson 1/3: {error_msg}")

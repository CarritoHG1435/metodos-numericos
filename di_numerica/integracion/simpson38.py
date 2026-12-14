import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from di_numerica.integracion.metodos.metodo_simpson38 import (
    MAX_BLOQUES_SIMBOLICOS,
    evaluar_lagrange_num,
    integral_referencia,
    simpson38,
    simpson38_tabla,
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


def _crear_grafica_simpson38(res, f=None, expr=None):
    """Grafica f(x) (opcional), los polinomios cúbicos P3(x) de Lagrange por bloque y el área sombreada."""
    a, b = res["a"], res["b"]
    pad_x = max(0.08 * (b - a), 0.1)
    fig = go.Figure()

    y_refs = [res["ys"]]

    # 1. Bloques cúbicos de Lagrange P3(x) con área sombreada
    colores_linea = ["#00C0F2", "#2EC4B6"]
    colores_relleno = ["rgba(0, 192, 242, 0.26)", "rgba(46, 196, 182, 0.24)"]

    for idx, bloque in enumerate(res["bloques"]):
        sx = bloque["nodos_x"]
        sy = bloque["nodos_y"]
        x_seg = np.linspace(sx[0], sx[-1], 100)
        y_seg = evaluar_lagrange_num(sx, sy, x_seg)
        y_refs.append(y_seg)

        color_l = colores_linea[idx % 2]
        color_r = colores_relleno[idx % 2]
        nombre_traza = (
            "P₃(x) Lagrange (cúbico)"
            if not res["es_compuesta"]
            else ("P₃(x) Lagrange (cúbicos)" if idx == 0 else None)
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
                f"x: %{{x:.5g}}<br>P₃(x): %{{y:.5g}}<br>"
                f"Área parcial: {bloque['area']:.6f}<extra></extra>"
            ),
        ))

    # 2. Divisiones verticales en los extremos de cada bloque cúbico (múltiplos de 3)
    xs_v, ys_v = [], []
    for i in range(0, len(res["xs"]), 3):
        xi, yi = res["xs"][i], res["ys"][i]
        xs_v.extend([xi, xi, None])
        ys_v.extend([0.0, yi, None])
    fig.add_trace(go.Scatter(
        x=xs_v,
        y=ys_v,
        mode="lines",
        name="Fronteras de bloque (x₃ⱼ)",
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

    modo_txt = f"Compuesta (n = {res['n']}, k = {res['num_bloques']})" if res["es_compuesta"] else "Simple (n = 3)"
    if expr is not None:
        titulo = f"{expr_a_html(expr)}  —  <i>Simpson 3/8 {modo_txt}</i>"
    else:
        titulo = f"<i>Regla de Simpson 3/8 {modo_txt} — Polinomios cúbicos P<sub>3</sub>(x)</i>"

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


st.title("🧱 Integración Numérica — Regla de Simpson 3/8")
st.markdown(
    "Aproxima $\\int_a^b f(x)\\,dx$ integrando **polinomios cúbicos interpolantes de Lagrange** $P_3(x)$ cada 4 nodos, "
    "en versión **simple** ($n = 3$) o **compuesta** ($n = 3k$ múltiplo de 3), con precisión $O(h^4)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/simpson38.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "simp38_df" not in st.session_state:
    xs_init = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    st.session_state.simp38_df = pd.DataFrame({
        "x": xs_init,
        "y": [round(float(np.sin(2.0 * v) + 1.5), 6) for v in xs_init],
    })
if "simp38_ver" not in st.session_state:
    st.session_state.simp38_ver = 0

modo = st.radio(
    "Modo de entrada",
    ["Desde función f(x) e intervalo [a, b]", "Desde tabla de puntos igualmente espaciados (xᵢ, f(xᵢ))"],
    horizontal=True,
    key="simp38_modo",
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
        key="simp38_func",
    )

    variante = st.radio(
        "Versión del método",
        ["Compuesta (n = 3k, múltiplo de 3)", "Simple (n = 3, un polinomio cúbico)"],
        horizontal=True,
        key="simp38_variante",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Límite inferior (a)", value=0.0, format="%.6g", key="simp38_a")
    with col2:
        b = st.number_input("Límite superior (b)", value=3.0, format="%.6g", key="simp38_b")
    with col3:
        if variante.startswith("Simple"):
            n = 3
            st.number_input("Subintervalos (n = 3)", value=3, min_value=3, max_value=3, disabled=True, key="simp38_n_simple")
        else:
            n = int(st.number_input("Subintervalos múltiplo de 3 (n = 3k)", value=6, min_value=3, step=3, key="simp38_n_comp"))

    calcular = st.button("🚀 Calcular Integral (Simpson 3/8)", type="primary", use_container_width=True, key="simp38_calc_fn")

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = simpson38(f, a, b, n=n)
            ref_exacta = integral_referencia(f, a, b)
            fig = _crear_grafica_simpson38(res, f=f, expr=expr)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

else:
    st.subheader("Tabla de puntos igualmente espaciados $(x_i, f(x_i))$")
    st.caption(
        "Simpson 3/8 requiere un número de subintervalos múltiplo de 3 (4, 7, 10, ... puntos). "
        "Con 4 puntos se aplica Simpson 3/8 Simple; con 7 o más puntos (3k + 1) se aplica Compuesta."
    )

    tabla_editada = st.data_editor(
        st.session_state.simp38_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("f(xᵢ)", format="%.6g", required=False),
        },
        key=f"editor_simp38_{st.session_state.simp38_ver}",
    )
    df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_info_cnt = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar bloque (+3 puntos)", key="simp38_add", use_container_width=True):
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
                "x": [round(base + paso, 6), round(base + 2.0 * paso, 6), round(base + 3.0 * paso, 6)],
                "y": [0.0, 0.0, 0.0],
            })
            st.session_state.simp38_df = pd.concat([df_actual, nuevos], ignore_index=True)
            st.session_state.simp38_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último bloque (-3 pts)", key="simp38_del", disabled=(len(df_actual) <= 4), use_container_width=True):
            quitar = 3 if len(df_actual) >= 7 else 1
            st.session_state.simp38_df = df_actual.iloc[:-quitar].copy()
            st.session_state.simp38_ver += 1
            st.rerun()
    with col_info_cnt:
        n_tab = max(len(df_actual) - 1, 0)
        estado = (
            "Simple (1 cúbico)"
            if n_tab == 3
            else (f"Compuesta ({n_tab // 3} cúbicos)" if (n_tab >= 3 and n_tab % 3 == 0) else "⚠️ n debe ser múltiplo de 3")
        )
        st.caption(f"Puntos: **{len(df_actual)}** · $n = {n_tab}$ · {estado}")

    calcular = st.button("🚀 Calcular Integral desde Tabla (Simpson 3/8)", type="primary", use_container_width=True, key="simp38_calc_tab")

    if calcular:
        try:
            if len(df_actual) < 4:
                raise ValueError("Debes ingresar al menos 4 puntos (n = 3 subintervalos).")
            if df_actual["x"].isna().any() or df_actual["y"].isna().any():
                raise ValueError("Todas las filas usadas deben tener valores numéricos en xᵢ y f(xᵢ).")
            xs = [float(v) for v in df_actual["x"].tolist()]
            ys = [float(v) for v in df_actual["y"].tolist()]
            res = simpson38_tabla(xs, ys)
            fig = _crear_grafica_simpson38(res)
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
            c4.metric("Bloques cúbicos k", f"{res['num_bloques']}")

        if res["es_compuesta"]:
            k = res["num_bloques"]
            st.latex(
                rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
                rf"\frac{{3}}{{8}}h\left[f_0 + 3\sum_{{j=1}}^{{{k}}}\bigl(f_{{3j-2}} + f_{{3j-1}}\bigr) + 2\sum_{{j=1}}^{{{k - 1}}} f_{{3j}} + f_{{{res['n']}}}\right] = {res['integral']:.6f}"
                rf"\qquad \left(h = {res['h']:.6g},\; n = {res['n']},\; k = {k}\right)"
            )
        else:
            st.latex(
                rf"\int_{{{res['a']:g}}}^{{{res['b']:g}}} f(x)\,dx \approx "
                rf"\frac{{3}}{{8}}h\bigl[f_0 + 3f_1 + 3f_2 + f_3\bigr] = {res['integral']:.6f}"
                rf"\qquad \left(h = {res['h']:.6g}\right)"
            )

        col_info, col_grafica = st.columns([0.82, 1.18], vertical_alignment="top")
        with col_info:
            tab_bloques, tab_nodos = st.tabs(["Desglose por bloque S₃ⱼ", "Nodos y pesos"])
            with tab_bloques:
                st.dataframe(res["df_bloques"], use_container_width=True, hide_index=True)
            with tab_nodos:
                st.dataframe(res["df_nodos"], use_container_width=True, hide_index=True)

            with st.expander("🧩 Polinomios interpolantes de Lagrange P₃(x)", expanded=(not res["es_compuesta"])):
                if res["num_bloques"] <= MAX_BLOQUES_SIMBOLICOS:
                    for bq in res["bloques"]:
                        pol_clean = _redondear_expr(bq["polinomio"])
                        st.markdown(f"**Bloque ${bq['etiqueta']}$** en $[{bq['x_inicio']:g}, {bq['x_fin']:g}]$:")
                        st.latex(
                            f"P_3(x) = {sp.latex(pol_clean)} \\implies "
                            f"\\int_{{{bq['x_inicio']:g}}}^{{{bq['x_fin']:g}}} P_3(x)\\,dx = {bq['area']:.6f}"
                        )
                else:
                    st.info(
                        f"Se muestran las áreas de los {res['num_bloques']} bloques cúbicos en la tabla y gráfica "
                        f"(la expansión simbólica en LaTeX se muestra cuando $k \\le {MAX_BLOQUES_SIMBOLICOS}$)."
                    )

        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular la Regla de Simpson 3/8: {error_msg}")

import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from di_numerica.derivacion.metodos.metodo_2_puntos import (
    FORMULAS_2_PUNTOS,
    derivada_2_puntos,
    derivada_2_puntos_tabla,
    evaluar_lagrange_num,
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
    """Evalúa una función vectorizada sobre un arreglo NumPy, incluso si devuelve escalar."""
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


def _crear_grafica_funcion(res, f, expr, df_exacta=None, mostrar_tangente_exacta=True):
    """Gráfica interactiva para modo función: f(x), P1(x) de Lagrange (secante), nodos y tangente exacta."""
    nodos_x = res["nodos_x"]
    nodos_y = res["nodos_y"]
    x0 = res["x0"]
    f0 = res["f0"]
    h = res["h"]

    x_min, x_max = min(nodos_x), max(nodos_x)
    pad_x = max(0.8 * (x_max - x_min), 0.5 * h, 0.25)
    x_grid = np.linspace(x_min - pad_x, x_max + pad_x, 400)

    y_f = _evaluar_vectorizado(f, x_grid)
    y_p1 = evaluar_lagrange_num(nodos_x, nodos_y, x_grid)

    fig = go.Figure()

    # 1. Función original f(x)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_f,
        mode="lines",
        name="f(x) original",
        line=dict(color="#FF4B4B", width=2.3),
    ))

    # 2. Polinomio interpolante de Lagrange P1(x) (recta secante)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_p1,
        mode="lines",
        name=f"P₁(x) Lagrange (pendiente = {res['derivada']:.4f})",
        line=dict(color="#00C0F2", width=2.8),
    ))

    y_refs = [y_f, nodos_y]

    # 3. Recta tangente exacta de f(x) en x0 (opcional)
    if mostrar_tangente_exacta and df_exacta is not None and np.isfinite(df_exacta):
        dx_tan = 0.7 * (x_max - x_min)
        x_tan = np.array([x0 - dx_tan, x0 + dx_tan])
        y_tan = f0 + df_exacta * (x_tan - x0)
        y_refs.append(y_tan)
        fig.add_trace(go.Scatter(
            x=x_tan,
            y=y_tan,
            mode="lines",
            name=f"Tangente exacta f'(x₀) = {df_exacta:.4f}",
            line=dict(color="#C084FC", width=2.2, dash="dash"),
        ))

    # 4. Nodos de interpolación usados para construir P1(x)
    etiquetas_nodos = ["x₀", "x₁"]
    fig.add_trace(go.Scatter(
        x=nodos_x,
        y=nodos_y,
        mode="markers+text",
        name="Nodos de Lagrange (xᵢ, f(xᵢ))",
        text=etiquetas_nodos,
        textposition="top center",
        textfont=dict(color="#00F2A9", size=12),
        marker=dict(color="#00F2A9", size=10, line=dict(color="white", width=1.2)),
        hovertemplate="Nodo %{text}<br>x: %{x:.6g}<br>f(x): %{y:.6g}<extra></extra>",
    ))

    # 5. Nodo objetivo donde se evalúa f'(x0)
    fig.add_trace(go.Scatter(
        x=[x0],
        y=[f0],
        mode="markers",
        name="Punto evaluado (x₀, f(x₀))",
        marker=dict(color="#FFD166", size=13, symbol="diamond", line=dict(color="white", width=1.2)),
        hovertemplate="Evaluación<br>x₀: %{x:.6g}<br>f(x₀): %{y:.6g}<extra></extra>",
    ))

    y_range = _rango_y_seguro(*y_refs, evaluar_lagrange_num(nodos_x, nodos_y, np.linspace(x_min, x_max, 50)))

    titulo = f"{expr_a_html(expr)}  —  <i>Polinomio de Lagrange P<sub>1</sub>(x)</i>"
    fig.update_layout(
        title=dict(text=titulo, font=dict(color="white", size=17), x=0.5, xanchor="center"),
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
            range=y_range,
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


def _crear_grafica_tabla(xs, ys, detalles):
    """Gráfica interactiva con slider por nodo mostrando el P1(x) de Lagrange usado en cada fila."""
    x_min, x_max = min(xs), max(xs)
    h = detalles[0]["h"]
    pad_x = max(0.15 * (x_max - x_min), 0.6 * h)
    y_range = _rango_y_seguro(ys)

    fig = go.Figure()

    # Traza 0 fija: todos los puntos de la tabla
    fig.add_trace(go.Scatter(
        x=xs,
        y=ys,
        mode="markers+lines",
        name="Datos de la tabla",
        line=dict(color="rgba(255, 255, 255, 0.25)", width=1.5, dash="dot"),
        marker=dict(color="rgba(255, 255, 255, 0.65)", size=7),
        hovertemplate="x: %{x:.6g}<br>f(x): %{y:.6g}<extra></extra>",
    ))

    def _trazas_para_detalle(det):
        sx = det["nodos_x"]
        sy = det["nodos_y"]
        x_lo, x_hi = min(sx), max(sx)
        margen = 0.35 * (x_hi - x_lo)
        x_seg = np.linspace(x_lo - margen, x_hi + margen, 120)
        y_seg = evaluar_lagrange_num(sx, sy, x_seg)
        return [
            go.Scatter(
                x=x_seg,
                y=y_seg,
                mode="lines",
                name="P₁(x) Lagrange local",
                line=dict(color="#00C0F2", width=3.0),
            ),
            go.Scatter(
                x=sx,
                y=sy,
                mode="markers",
                name="Nodos del stencil (2 pts)",
                marker=dict(color="#00F2A9", size=11, line=dict(color="white", width=1.2)),
                hovertemplate="Stencil<br>x: %{x:.6g}<br>f(x): %{y:.6g}<extra></extra>",
            ),
            go.Scatter(
                x=[det["x0"]],
                y=[det["f0"]],
                mode="markers",
                name="Nodo evaluado",
                marker=dict(color="#FFD166", size=13, symbol="diamond", line=dict(color="white", width=1.2)),
                hovertemplate=(
                    f"x = %{{x:.6g}}<br>f(x) = %{{y:.6g}}<br>"
                    f"f'(x) ≈ {det['derivada']:.6f} ({det['nombre_formula']})<extra></extra>"
                ),
            ),
        ]

    for traza in _trazas_para_detalle(detalles[0]):
        fig.add_trace(traza)

    frames = [
        go.Frame(
            data=_trazas_para_detalle(det),
            traces=[1, 2, 3],
            name=str(i),
        )
        for i, det in enumerate(detalles)
    ]
    fig.frames = frames

    pasos = [
        dict(
            method="animate",
            args=[
                [str(i)],
                dict(mode="immediate", frame=dict(duration=0, redraw=True), transition=dict(duration=0)),
            ],
            label=f"x{i}={det['x0']:g}",
        )
        for i, det in enumerate(detalles)
    ]

    fig.update_layout(
        title=dict(
            text="<i>Polinomio de Lagrange P<sub>1</sub>(x) por nodo (Fórmula de 2 Puntos)</i>",
            font=dict(color="white", size=17),
            x=0.5,
            xanchor="center",
        ),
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
            range=y_range,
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
        sliders=[dict(
            active=0,
            x=0.05,
            len=0.9,
            y=-0.16,
            xanchor="left",
            yanchor="top",
            currentvalue=dict(prefix="Nodo inspeccionado: ", font=dict(color="white")),
            pad=dict(t=15, b=10),
            steps=pasos,
            bgcolor="#262730",
            bordercolor="white",
            font=dict(color="white"),
            activebgcolor="#FF4B4B",
        )],
        margin=dict(l=40, r=40, t=60, b=95),
    )
    return fig


st.title("⚡ Derivación Numérica — Fórmula de 2 Puntos")
st.markdown(
    "Aproxima $f'(x_0)$ derivando el **polinomio interpolante de Lagrange de grado 1** $P_1(x)$ "
    "(recta secante) que pasa por 2 nodos igualmente espaciados, con precisión $O(h)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/derivacion/docs/2_puntos.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "deriv2_df" not in st.session_state:
    xs_init = [0.0, 0.4, 0.8, 1.2, 1.6, 2.0]
    st.session_state.deriv2_df = pd.DataFrame({
        "x": xs_init,
        "y": [round(float(np.sin(v)), 6) for v in xs_init],
    })
if "deriv2_ver" not in st.session_state:
    st.session_state.deriv2_ver = 0

modo = st.radio(
    "Modo de entrada",
    ["Desde función f(x), punto x₀ y paso h", "Desde tabla de puntos igualmente espaciados (xᵢ, f(xᵢ))"],
    horizontal=True,
    key="deriv2_modo",
)

valido = False
error_msg = None
res = None
expr = None
df_exacta = None
df_tabla = None
detalles = []
fig = None

if modo == "Desde función f(x), punto x₀ y paso h":
    funcion_str = st.text_input(
        "Función f(x)",
        value="sin(x)",
        help="Usa sintaxis Python/SymPy, ej: sin(x), exp(x), x**3 - 2*x",
        key="deriv2_func",
    )

    col1, col2, col3 = st.columns([0.28, 0.28, 0.44])
    with col1:
        x0 = st.number_input("Punto x₀", value=0.5, format="%.6g", key="deriv2_x0")
    with col2:
        h = st.number_input("Paso h (> 0)", value=0.6, min_value=1e-6, step=0.1, format="%.6g", key="deriv2_h")
    with col3:
        opciones_tipo = {
            "Progresiva (hacia adelante: x₀, x₀ + h)": "progresiva",
            "Regresiva (hacia atrás: x₀ - h, x₀)": "regresiva",
        }
        tipo_label = st.selectbox("Variante de fórmula", list(opciones_tipo.keys()), key="deriv2_tipo")
        tipo = opciones_tipo[tipo_label]

    mostrar_tangente_exacta = st.checkbox(
        "Mostrar recta tangente exacta de f(x) en x₀ para comparar",
        value=True,
        key="deriv2_tan_exacta",
    )

    calcular = st.button("🚀 Calcular Derivada (2 Puntos)", type="primary", use_container_width=True, key="deriv2_calc_fn")

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = derivada_2_puntos(f, x0, h, tipo=tipo)

            sym_x = sp.Symbol("x")
            dexpr = sp.diff(expr, sym_x)
            try:
                val_ex = complex(sp.N(dexpr.subs(sym_x, x0)))
                df_exacta = float(val_ex.real) if abs(val_ex.imag) < 1e-12 else None
            except Exception:
                df_exacta = None

            fig = _crear_grafica_funcion(
                res,
                f,
                expr,
                df_exacta=df_exacta,
                mostrar_tangente_exacta=mostrar_tangente_exacta,
            )
            valido = True
        except Exception as exc:
            error_msg = str(exc)

else:
    st.subheader("Tabla de puntos igualmente espaciados $(x_i, f(x_i))$")
    st.caption("Ingresa al menos 2 puntos con paso constante h. Usa el slider de la gráfica para inspeccionar el polinomio de Lagrange P₁(x) en cada nodo.")

    tabla_editada = st.data_editor(
        st.session_state.deriv2_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("f(xᵢ)", format="%.6g", required=False),
        },
        key=f"editor_deriv2_{st.session_state.deriv2_ver}",
    )
    df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_pref = st.columns([0.28, 0.28, 0.44], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar punto", key="deriv2_add", use_container_width=True):
            xs_validos = df_actual["x"].dropna().tolist()
            if len(xs_validos) >= 2:
                paso = float(xs_validos[-1]) - float(xs_validos[-2])
                nuevo_x = round(float(xs_validos[-1]) + (paso if paso > 0 else 0.4), 6)
            elif len(xs_validos) == 1:
                nuevo_x = round(float(xs_validos[-1]) + 0.4, 6)
            else:
                nuevo_x = 0.0
            st.session_state.deriv2_df = pd.concat(
                [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0]})],
                ignore_index=True,
            )
            st.session_state.deriv2_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último punto", key="deriv2_del", disabled=(len(df_actual) <= 2), use_container_width=True):
            st.session_state.deriv2_df = df_actual.iloc[:-1].copy()
            st.session_state.deriv2_ver += 1
            st.rerun()
    with col_pref:
        pref_label = st.selectbox(
            "Fórmula en nodos interiores",
            ["Progresiva (hacia adelante)", "Regresiva (hacia atrás)"],
            key="deriv2_pref_interior",
        )
        pref_interior = "progresiva" if pref_label.startswith("Progresiva") else "regresiva"

    calcular = st.button("🚀 Calcular Derivadas de la Tabla (2 Puntos)", type="primary", use_container_width=True, key="deriv2_calc_tab")

    if calcular:
        try:
            if len(df_actual) < 2:
                raise ValueError("Debes ingresar al menos 2 puntos (x, f(x)).")
            if df_actual["x"].isna().any() or df_actual["y"].isna().any():
                raise ValueError("Todas las filas usadas deben tener valores numéricos en xᵢ y f(xᵢ).")
            xs = [float(v) for v in df_actual["x"].tolist()]
            ys = [float(v) for v in df_actual["y"].tolist()]
            df_tabla, detalles = derivada_2_puntos_tabla(xs, ys, preferencia_interior=pref_interior)
            fig = _crear_grafica_tabla(
                df_tabla["xᵢ"].tolist(),
                df_tabla["f(xᵢ)"].tolist(),
                detalles,
            )
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        if modo == "Desde función f(x), punto x₀ y paso h":
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Aproximación P₁'(x₀)", f"{res['derivada']:.6f}")
            if df_exacta is not None:
                err_abs = abs(df_exacta - res["derivada"])
                err_rel = (err_abs / abs(df_exacta) * 100.0) if abs(df_exacta) > 1e-15 else 0.0
                c2.metric("Derivada exacta f'(x₀)", f"{df_exacta:.6f}")
                c3.metric("Error absoluto", f"{err_abs:.2e}")
                c4.metric("Error relativo", f"{err_rel:.4f}%")
            else:
                c2.metric("Derivada exacta", "N/A")
                c3.metric("Paso h", f"{res['h']:g}")
                c4.metric("Orden de error", "O(h)")

            st.latex(f"{res['formula_latex']} \\qquad \\text{{con }} {res['error_latex']}")

            col_info, col_grafica = st.columns([0.78, 1.22], vertical_alignment="top")
            with col_info:
                st.markdown("**Nodos del polinomio de Lagrange**")
                df_nodos = pd.DataFrame({
                    "Nodo": ["x₀", "x₁"],
                    "x": res["nodos_x"],
                    "f(x)": res["nodos_y"],
                    "Evaluado": ["★" if i == res["indice_objetivo"] else "" for i in range(2)],
                })
                st.dataframe(df_nodos, use_container_width=True, hide_index=True)

                with st.expander("🧩 Polinomio de Lagrange P₁(x) y su derivada", expanded=True):
                    pol_clean = _redondear_expr(res["polinomio"])
                    dpol_clean = _redondear_expr(res["derivada_polinomio"])
                    st.latex(f"P_1(x) = {sp.latex(pol_clean)}")
                    st.latex(f"P_1'(x) = {sp.latex(dpol_clean)}")
                    st.caption(
                        "La fórmula de 2 puntos es exactamente la pendiente constante de la recta interpolante P₁(x)."
                    )

            with col_grafica:
                st.plotly_chart(fig, use_container_width=True)
        else:
            st.success(f"Paso constante detectado: **$h = {detalles[0]['h']:g}$** · {len(detalles)} nodos procesados.")
            col_tabla, col_grafica = st.columns([0.85, 1.15], vertical_alignment="top")
            with col_tabla:
                st.subheader("Derivadas aproximadas")
                st.dataframe(df_tabla, use_container_width=True, hide_index=True)

                with st.expander("🧩 Polinomios de Lagrange P₁(x) usados por nodo"):
                    for i, det in enumerate(detalles):
                        pol_clean = _redondear_expr(det["polinomio"])
                        st.markdown(f"**Nodo $x_{i} = {det['x0']:g}$** ({det['nombre_formula']}):")
                        st.latex(f"P_1(x) = {sp.latex(pol_clean)} \\implies P_1'({det['x0']:g}) = {det['derivada']:.6f}")

            with col_grafica:
                st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular la derivada de 2 puntos: {error_msg}")

import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from di_numerica.derivacion.metodos.metodo_5_puntos import (
    derivada_5_puntos,
    derivada_5_puntos_tabla,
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


def _crear_grafica_funcion(res, f, expr, df_exacta=None, mostrar_tangentes=True):
    """Gráfica interactiva para modo función: f(x), P4(x) de Lagrange (grado 4), nodos y tangentes."""
    nodos_x = res["nodos_x"]
    nodos_y = res["nodos_y"]
    x0 = res["x0"]
    f0 = res["f0"]
    h = res["h"]

    x_min, x_max = min(nodos_x), max(nodos_x)
    amplitud_x = max(x_max - x_min, 4.0 * h)
    pad_x = max(0.2 * amplitud_x, 0.25 * h)
    x_grid = np.linspace(x_min - pad_x, x_max + pad_x, 500)

    y_f = _evaluar_vectorizado(f, x_grid)
    y_p4 = evaluar_lagrange_num(nodos_x, nodos_y, x_grid)
    # Usamos los valores de P4(x) dentro del stencil para fijar el eje Y sin distorsión por extremos
    y_p4_stencil = evaluar_lagrange_num(nodos_x, nodos_y, np.linspace(x_min, x_max, 180))

    fig = go.Figure()

    # 1. Función original f(x)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_f,
        mode="lines",
        name="f(x) original",
        line=dict(color="#FF4B4B", width=2.3),
    ))

    # 2. Polinomio interpolante de Lagrange P4(x) (grado 4)
    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_p4,
        mode="lines",
        name="P₄(x) Lagrange (grado 4)",
        line=dict(color="#00C0F2", width=2.8),
    ))

    y_refs = [y_f, y_p4_stencil, nodos_y]

    # 3. Rectas tangentes en el nodo evaluado
    if mostrar_tangentes:
        dx_tan = 0.28 * amplitud_x
        x_tan = np.array([x0 - dx_tan, x0 + dx_tan])
        y_tan_aprox = f0 + res["derivada"] * (x_tan - x0)
        y_refs.append(y_tan_aprox)
        fig.add_trace(go.Scatter(
            x=x_tan,
            y=y_tan_aprox,
            mode="lines",
            name=f"Tangente de P₄(x): P₄'(x*) = {res['derivada']:.4f}",
            line=dict(color="#FFA500", width=2.4),
        ))

        if df_exacta is not None and np.isfinite(df_exacta):
            y_tan_exacta = f0 + df_exacta * (x_tan - x0)
            y_refs.append(y_tan_exacta)
            fig.add_trace(go.Scatter(
                x=x_tan,
                y=y_tan_exacta,
                mode="lines",
                name=f"Tangente exacta: f'(x*) = {df_exacta:.4f}",
                line=dict(color="#C084FC", width=2.1, dash="dash"),
            ))

    # 4. Nodos de interpolación (x0, x1, x2, x3, x4)
    etiquetas_nodos = ["x₀", "x₁", "x₂", "x₃", "x₄"]
    fig.add_trace(go.Scatter(
        x=nodos_x,
        y=nodos_y,
        mode="markers+text",
        name="Nodos de Lagrange (5 pts)",
        text=etiquetas_nodos,
        textposition="top center",
        textfont=dict(color="#00F2A9", size=12),
        marker=dict(color="#00F2A9", size=10, line=dict(color="white", width=1.2)),
        hovertemplate="Nodo %{text}<br>x: %{x:.6g}<br>f(x): %{y:.6g}<extra></extra>",
    ))

    # 5. Nodo objetivo donde se evalúa la derivada
    fig.add_trace(go.Scatter(
        x=[x0],
        y=[f0],
        mode="markers",
        name=f"Punto evaluado ({etiquetas_nodos[res['indice_objetivo']]})",
        marker=dict(color="#FFD166", size=13, symbol="diamond", line=dict(color="white", width=1.2)),
        hovertemplate="Evaluación<br>x*: %{x:.6g}<br>f(x*): %{y:.6g}<extra></extra>",
    ))

    y_range = _rango_y_seguro(*y_refs)

    titulo = f"{expr_a_html(expr)}  —  <i>Polinomio de Lagrange P<sub>4</sub>(x)</i>"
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
    """Gráfica interactiva con slider por nodo mostrando el P4(x) de Lagrange local y su tangente."""
    x_min, x_max = min(xs), max(xs)
    h = detalles[0]["h"]
    pad_x = max(0.12 * (x_max - x_min), 0.5 * h)

    y_refs = [ys]
    for det in detalles:
        sx, sy = det["nodos_x"], det["nodos_y"]
        y_refs.append(evaluar_lagrange_num(sx, sy, np.linspace(min(sx), max(sx), 100)))
    y_range = _rango_y_seguro(*y_refs)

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
        margen = 0.1 * (x_hi - x_lo)
        x_seg = np.linspace(x_lo - margen, x_hi + margen, 180)
        y_seg = evaluar_lagrange_num(sx, sy, x_seg)

        dx_tan = 0.28 * (x_hi - x_lo)
        x_tan = np.array([det["x0"] - dx_tan, det["x0"] + dx_tan])
        y_tan = det["f0"] + det["derivada"] * (x_tan - det["x0"])

        return [
            go.Scatter(
                x=x_seg,
                y=y_seg,
                mode="lines",
                name="P₄(x) Lagrange local",
                line=dict(color="#00C0F2", width=3.0),
            ),
            go.Scatter(
                x=x_tan,
                y=y_tan,
                mode="lines",
                name="Tangente de P₄(x)",
                line=dict(color="#FFA500", width=2.3),
            ),
            go.Scatter(
                x=sx,
                y=sy,
                mode="markers",
                name="Nodos del stencil (5 pts)",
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
            traces=[1, 2, 3, 4],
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
            text="<i>Polinomio de Lagrange P<sub>4</sub>(x) por nodo (Fórmula de 5 Puntos)</i>",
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


st.title("⚡ Derivación Numérica — Fórmula de 5 Puntos")
st.markdown(
    "Aproxima $f'(x^*)$ derivando el **polinomio interpolante de Lagrange de grado 4** $P_4(x)$ "
    "que pasa por 5 nodos igualmente espaciados, logrando alta precisión de orden $O(h^4)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/derivacion/docs/5_puntos.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

if "deriv5_df" not in st.session_state:
    xs_init = [0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.4]
    f_init = lambda v: np.sin(2.0 * v) * np.exp(-0.2 * v)
    st.session_state.deriv5_df = pd.DataFrame({
        "x": xs_init,
        "y": [round(float(f_init(v)), 6) for v in xs_init],
    })
if "deriv5_ver" not in st.session_state:
    st.session_state.deriv5_ver = 0

modo = st.radio(
    "Modo de entrada",
    ["Desde función f(x), punto x* y paso h", "Desde tabla de puntos igualmente espaciados (xᵢ, f(xᵢ))"],
    horizontal=True,
    key="deriv5_modo",
)

valido = False
error_msg = None
res = None
expr = None
df_exacta = None
df_tabla = None
detalles = []
fig = None

if modo == "Desde función f(x), punto x* y paso h":
    funcion_str = st.text_input(
        "Función f(x)",
        value="sin(2*x) * exp(-0.2*x)",
        help="Usa sintaxis Python/SymPy, ej: sin(2*x) * exp(-0.2*x), cos(2*x) + 0.5*sin(3*x)",
        key="deriv5_func",
    )

    col1, col2, col3 = st.columns([0.24, 0.24, 0.52])
    with col1:
        x0 = st.number_input("Punto x*", value=1.0, format="%.6g", key="deriv5_x0")
    with col2:
        h = st.number_input("Paso h (> 0)", value=0.4, min_value=1e-6, step=0.1, format="%.6g", key="deriv5_h")
    with col3:
        opciones_tipo = {
            "Centrada en x₂ (x*-2h ... x*+2h) — mayor precisión": "centrada",
            "Extremo izquierdo x₀ (x* ... x*+4h)": "extremo_izq",
            "Interior izquierdo x₁ (x*-h ... x*+3h)": "interior_izq",
            "Interior derecho x₃ (x*-3h ... x*+h)": "interior_der",
            "Extremo derecho x₄ (x*-4h ... x*)": "extremo_der",
        }
        tipo_label = st.selectbox("Variante de fórmula", list(opciones_tipo.keys()), key="deriv5_tipo")
        tipo = opciones_tipo[tipo_label]

    mostrar_tangentes = st.checkbox(
        "Mostrar rectas tangentes de P₄(x) y f(x) en x*",
        value=True,
        key="deriv5_tangentes",
    )

    calcular = st.button("🚀 Calcular Derivada (5 Puntos)", type="primary", use_container_width=True, key="deriv5_calc_fn")

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = derivada_5_puntos(f, x0, h, tipo=tipo)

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
                mostrar_tangentes=mostrar_tangentes,
            )
            valido = True
        except Exception as exc:
            error_msg = str(exc)

else:
    st.subheader("Tabla de puntos igualmente espaciados $(x_i, f(x_i))$")
    st.caption(
        "Ingresa al menos 5 puntos con paso constante h. Se elige automáticamente la fórmula óptima "
        "de 5 puntos en cada nodo (centrada en los interiores, interiores en índices 1 y n-1, extremos en las fronteras)."
    )

    tabla_editada = st.data_editor(
        st.session_state.deriv5_df,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("f(xᵢ)", format="%.6g", required=False),
        },
        key=f"editor_deriv5_{st.session_state.deriv5_ver}",
    )
    df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)

    col_add, col_del, col_count = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
    with col_add:
        if st.button("➕ Agregar punto", key="deriv5_add", use_container_width=True):
            xs_validos = df_actual["x"].dropna().tolist()
            if len(xs_validos) >= 2:
                paso = float(xs_validos[-1]) - float(xs_validos[-2])
                nuevo_x = round(float(xs_validos[-1]) + (paso if paso > 0 else 0.4), 6)
            elif len(xs_validos) == 1:
                nuevo_x = round(float(xs_validos[-1]) + 0.4, 6)
            else:
                nuevo_x = 0.0
            st.session_state.deriv5_df = pd.concat(
                [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [0.0]})],
                ignore_index=True,
            )
            st.session_state.deriv5_ver += 1
            st.rerun()
    with col_del:
        if st.button("➖ Quitar último punto", key="deriv5_del", disabled=(len(df_actual) <= 5), use_container_width=True):
            st.session_state.deriv5_df = df_actual.iloc[:-1].copy()
            st.session_state.deriv5_ver += 1
            st.rerun()
    with col_count:
        st.caption(f"Puntos actuales: **{len(df_actual)}** (mínimo 5)")

    calcular = st.button("🚀 Calcular Derivadas de la Tabla (5 Puntos)", type="primary", use_container_width=True, key="deriv5_calc_tab")

    if calcular:
        try:
            if len(df_actual) < 5:
                raise ValueError("Debes ingresar al menos 5 puntos (x, f(x)).")
            if df_actual["x"].isna().any() or df_actual["y"].isna().any():
                raise ValueError("Todas las filas usadas deben tener valores numéricos en xᵢ y f(xᵢ).")
            xs = [float(v) for v in df_actual["x"].tolist()]
            ys = [float(v) for v in df_actual["y"].tolist()]
            df_tabla, detalles = derivada_5_puntos_tabla(xs, ys)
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
        if modo == "Desde función f(x), punto x* y paso h":
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Aproximación P₄'(x*)", f"{res['derivada']:.6f}")
            if df_exacta is not None:
                err_abs = abs(df_exacta - res["derivada"])
                err_rel = (err_abs / abs(df_exacta) * 100.0) if abs(df_exacta) > 1e-15 else 0.0
                c2.metric("Derivada exacta f'(x*)", f"{df_exacta:.6f}")
                c3.metric("Error absoluto", f"{err_abs:.2e}")
                c4.metric("Error relativo", f"{err_rel:.4f}%")
            else:
                c2.metric("Derivada exacta", "N/A")
                c3.metric("Paso h", f"{res['h']:g}")
                c4.metric("Orden de error", "O(h⁴)")

            st.latex(f"{res['formula_latex']} \\qquad \\text{{con }} {res['error_latex']}")

            col_info, col_grafica = st.columns([0.78, 1.22], vertical_alignment="top")
            with col_info:
                st.markdown("**Nodos del polinomio de Lagrange**")
                df_nodos = pd.DataFrame({
                    "Nodo": ["x₀", "x₁", "x₂", "x₃", "x₄"],
                    "x": res["nodos_x"],
                    "f(x)": res["nodos_y"],
                    "Evaluado": ["★" if i == res["indice_objetivo"] else "" for i in range(5)],
                })
                st.dataframe(df_nodos, use_container_width=True, hide_index=True)

                with st.expander("🧩 Polinomio de Lagrange P₄(x) y su derivada", expanded=True):
                    pol_clean = _redondear_expr(res["polinomio"])
                    dpol_clean = _redondear_expr(res["derivada_polinomio"])
                    st.latex(f"P_4(x) = {sp.latex(pol_clean)}")
                    st.latex(f"P_4'(x) = {sp.latex(dpol_clean)}")
                    st.caption(
                        f"Evaluando la derivada del polinomio de Lagrange de grado 4 en x* = {res['x0']:g} se obtiene "
                        f"P₄'({res['x0']:g}) = {res['derivada']:.6f}."
                    )

            with col_grafica:
                st.plotly_chart(fig, use_container_width=True)
        else:
            st.success(f"Paso constante detectado: **$h = {detalles[0]['h']:g}$** · {len(detalles)} nodos procesados.")
            col_tabla, col_grafica = st.columns([0.85, 1.15], vertical_alignment="top")
            with col_tabla:
                st.subheader("Derivadas aproximadas")
                st.dataframe(df_tabla, use_container_width=True, hide_index=True)

                with st.expander("🧩 Polinomios de Lagrange P₄(x) usados por nodo"):
                    for i, det in enumerate(detalles):
                        pol_clean = _redondear_expr(det["polinomio"])
                        st.markdown(f"**Nodo $x_{i} = {det['x0']:g}$** ({det['nombre_formula']}):")
                        st.latex(f"P_4(x) = {sp.latex(pol_clean)} \\implies P_4'({det['x0']:g}) = {det['derivada']:.6f}")

            with col_grafica:
                st.plotly_chart(fig, use_container_width=True)
    else:
        st.error(f"Error al calcular la derivada de 5 puntos: {error_msg}")

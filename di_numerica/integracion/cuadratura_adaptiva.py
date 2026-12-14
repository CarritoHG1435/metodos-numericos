import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go

from di_numerica.integracion.metodos.metodo_cuadratura_adaptiva import cuadratura_adaptiva
from di_numerica.integracion.metodos.metodo_simpson13 import evaluar_lagrange_num, integral_referencia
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
        return [-2.0, 2.0]
    y_min = min(0.0, float(np.min(valores)))
    y_max = max(0.0, float(np.max(valores)))
    amplitud = max(y_max - y_min, 1.0)
    pad = 0.16 * amplitud
    return [y_min - pad, y_max + pad]


def _calcular_posiciones_arbol(raiz):
    """Asigna coordenadas (x, y) sin solapamiento mediante recorrido in-order en las hojas."""
    pos = {}
    hoja_idx = {"x": 0.0}

    def _asignar(nodo):
        if nodo.es_hoja or (nodo.izq is None and nodo.der is None):
            x_val = hoja_idx["x"]
            hoja_idx["x"] += 1.0
        else:
            x_izq = _asignar(nodo.izq)
            x_der = _asignar(nodo.der)
            x_val = 0.5 * (x_izq + x_der)
        pos[nodo.id] = (x_val, -float(nodo.profundidad))
        return x_val

    _asignar(raiz)
    return pos


def _crear_grafica_arbol(res, mostrar_tarjetas=True):
    """Construye el árbol binario interactivo de Cuadratura Adaptativa en Plotly."""
    raiz = res["raiz"]
    nodos = res["nodos"]
    pos = _calcular_posiciones_arbol(raiz)

    # Aristas padre -> hijo
    edge_x, edge_y = [], []
    for nd in nodos:
        if nd.parent_id is not None:
            px, py = pos[nd.parent_id]
            cx, cy = pos[nd.id]
            edge_x.extend([px, cx, None])
            edge_y.extend([py, cy, None])

    fig = go.Figure()

    fig.add_trace(go.Scatter(
        x=edge_x,
        y=edge_y,
        mode="lines",
        line=dict(color="rgba(255, 255, 255, 0.45)", width=1.8),
        hoverinfo="skip",
        showlegend=False,
    ))

    # Agrupar nodos por estado para leyenda clara
    grupos = [
        ("Aceptado (hoja)", "#00F2A9", lambda nd: nd.aceptado),
        ("Subdividido", "#00C0F2", lambda nd: (not nd.es_hoja)),
        ("Límite de profundidad", "#FFA500", lambda nd: nd.limite_profundidad),
    ]

    for nombre_g, color_g, predicado in grupos:
        sub = [nd for nd in nodos if predicado(nd)]
        if not sub:
            continue
        xs_g = [pos[nd.id][0] for nd in sub]
        ys_g = [pos[nd.id][1] for nd in sub]
        hovers = [
            (
                f"<b>Nodo #{nd.id} ({nd.lado} · Nivel {nd.profundidad})</b><br>"
                f"Inicio (a): {nd.a:.6g}<br>"
                f"Fin (b): {nd.b:.6g}<br>"
                f"Error deseado: {nd.error_deseado:.3e}<br>"
                f"Error actual: {nd.error_actual:.3e}<br>"
                f"Aprox. integral: {nd.aproximacion:.6f}<br>"
                f"Estado: {nombre_g}"
            )
            for nd in sub
        ]
        fig.add_trace(go.Scatter(
            x=xs_g,
            y=ys_g,
            mode="markers",
            name=f"{nombre_g} ({len(sub)})",
            marker=dict(color=color_g, size=14 if not mostrar_tarjetas else 10, line=dict(color="white", width=1.2)),
            hovertext=hovers,
            hoverinfo="text",
        ))

    # Tarjetas con los 5 datos requeridos dentro de cada nodo
    if mostrar_tarjetas:
        for nd in nodos:
            nx, ny = pos[nd.id]
            if nd.aceptado:
                borde = "#00F2A9"
                fondo = "rgba(14, 52, 42, 0.92)"
            elif nd.limite_profundidad:
                borde = "#FFA500"
                fondo = "rgba(66, 44, 14, 0.92)"
            else:
                borde = "#00C0F2"
                fondo = "rgba(18, 42, 64, 0.92)"

            texto_nodo = (
                f"<b>#{nd.id} [{nd.a:.4g}, {nd.b:.4g}]</b><br>"
                f"ε<sub>des</sub>: {nd.error_deseado:.2e} | ε<sub>act</sub>: {nd.error_actual:.2e}<br>"
                f"I ≈ {nd.aproximacion:.5f}"
            )
            fig.add_annotation(
                x=nx,
                y=ny,
                text=texto_nodo,
                showarrow=False,
                bgcolor=fondo,
                bordercolor=borde,
                borderwidth=1.5,
                borderpad=5,
                font=dict(color="white", size=10),
            )

    prof_max = res["profundidad_max_alcanzada"]
    num_hojas = len(res["hojas"])
    altura = max(420, 130 * (prof_max + 1))

    fig.update_layout(
        title=dict(
            text="<i>Árbol de Cuadratura Adaptativa (a, b, ε<sub>deseado</sub>, ε<sub>actual</sub>, I)</i>",
            font=dict(color="white", size=17),
            x=0.5,
            xanchor="center",
        ),
        paper_bgcolor="#0e1117",
        plot_bgcolor="#262730",
        font=dict(color="white"),
        hovermode="closest",
        height=altura,
        xaxis=dict(
            range=[-0.7, max(num_hojas - 0.3, 0.7)],
            showgrid=False,
            zeroline=False,
            showticklabels=False,
            showline=False,
        ),
        yaxis=dict(
            title="Nivel de subdivisión",
            range=[-prof_max - 0.55, 0.55],
            tickvals=[-k for k in range(prof_max + 1)],
            ticktext=[f"Nivel {k}" for k in range(prof_max + 1)],
            showgrid=True,
            gridcolor="rgba(255, 255, 255, 0.08)",
            zeroline=False,
        ),
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=1.01,
            xanchor="center",
            x=0.5,
            bgcolor="rgba(38, 39, 48, 0.85)",
            bordercolor="white",
            borderwidth=1,
            font=dict(color="white"),
        ),
        margin=dict(l=60, r=30, t=85, b=30),
    )
    return fig


def _crear_grafica_integral(res, f, expr):
    """Gráfica Plotly interactiva (sin animación) de f(x) y los paneles adaptativos de Simpson 1/3."""
    a, b = res["a"], res["b"]
    hojas = res["hojas"]
    pad_x = max(0.08 * (b - a), 0.1)

    x_grid = np.linspace(a - pad_x, b + pad_x, 500)
    y_f = _evaluar_vectorizado(f, x_grid)

    fig = go.Figure()
    y_refs = [y_f]

    colores_nivel = [
        ("#00C0F2", "rgba(0, 192, 242, 0.24)"),
        ("#2EC4B6", "rgba(46, 196, 182, 0.24)"),
        ("#8038FF", "rgba(128, 56, 255, 0.24)"),
        ("#FF9F1C", "rgba(255, 159, 28, 0.24)"),
        ("#E71D36", "rgba(231, 29, 54, 0.24)"),
    ]

    bordes_x, bordes_y = [], []
    nodos_pts_x, nodos_pts_y = [], []

    for idx, hoja in enumerate(hojas):
        xa, xb = hoja.a, hoja.b
        xm = 0.5 * (xa + xb)
        sx = [xa, xm, xb]
        sy = [float(f(xa)), float(f(xm)), float(f(xb))]
        x_seg = np.linspace(xa, xb, 40)
        y_seg = evaluar_lagrange_num(sx, sy, x_seg)
        y_refs.append(y_seg)

        col_l, col_r = colores_nivel[hoja.profundidad % len(colores_nivel)]
        fig.add_trace(go.Scatter(
            x=x_seg,
            y=y_seg,
            mode="lines",
            fill="tozeroy",
            fillcolor=col_r,
            name="Paneles adaptativos (Simpson 1/3)" if idx == 0 else None,
            showlegend=(idx == 0),
            line=dict(color=col_l, width=2.2),
            hovertemplate=(
                f"Hoja #{hoja.id} (Nivel {hoja.profundidad})<br>"
                f"[{xa:.5g}, {xb:.5g}]<br>"
                f"I ≈ {hoja.aproximacion:.6f}<br>"
                f"ε_act = {hoja.error_actual:.2e} ≤ {hoja.error_deseado:.2e}<extra></extra>"
            ),
        ))

        bordes_x.extend([xa, xa, None])
        bordes_y.extend([0.0, sy[0], None])
        nodos_pts_x.extend([xa, xm])
        nodos_pts_y.extend([sy[0], sy[1]])

    if hojas:
        fb_last = float(f(b))
        bordes_x.extend([b, b, None])
        bordes_y.extend([0.0, fb_last, None])
        nodos_pts_x.append(b)
        nodos_pts_y.append(fb_last)

    fig.add_trace(go.Scatter(
        x=bordes_x,
        y=bordes_y,
        mode="lines",
        name="Bordes de subintervalos",
        line=dict(color="rgba(255, 255, 255, 0.45)", width=1.1, dash="dot"),
        hoverinfo="skip",
    ))

    fig.add_trace(go.Scatter(
        x=x_grid,
        y=y_f,
        mode="lines",
        name="f(x) original",
        line=dict(color="#FF4B4B", width=2.5),
    ))

    if len(nodos_pts_x) <= 65:
        fig.add_trace(go.Scatter(
            x=nodos_pts_x,
            y=nodos_pts_y,
            mode="markers",
            name="Nodos evaluados",
            marker=dict(color="#00F2A9", size=8, line=dict(color="white", width=1)),
            hovertemplate="x: %{x:.6g}<br>f(x): %{y:.6g}<extra></extra>",
        ))

    titulo = f"{expr_a_html(expr)}  —  <i>Partición Adaptativa ({len(hojas)} subintervalos)</i>"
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


def _formatear_df_nodos(df):
    df_fmt = df.copy()
    for col in ["Inicio (a)", "Fin (b)", "Aprox. integral"]:
        df_fmt[col] = df_fmt[col].apply(lambda v: f"{float(v):.6f}")
    for col in ["Error deseado", "Error actual"]:
        df_fmt[col] = df_fmt[col].apply(lambda v: f"{float(v):.2e}")
    return df_fmt


def _formatear_df_hojas(df):
    df_fmt = df.copy()
    for col in ["Inicio (a)", "Fin (b)", "Ancho (b - a)", "Aprox. integral"]:
        df_fmt[col] = df_fmt[col].apply(lambda v: f"{float(v):.6f}")
    for col in ["Error deseado", "Error actual"]:
        df_fmt[col] = df_fmt[col].apply(lambda v: f"{float(v):.2e}")
    return df_fmt


st.title("🧱 Integración Numérica — Cuadratura Adaptativa")
st.markdown(
    "Aproxima $\\int_a^b f(x)\\,dx$ aplicando **Simpson 1/3 recursivo** y construyendo el **árbol binario de subdivisión**, "
    "registrando en cada nodo $(a, b)$, el error deseado, el error actual estimado y la aproximación de la integral."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/cuadratura_adaptiva.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

valido = False
error_msg = None
res = None
expr = None
ref_exacta = None
fig_arbol = None
fig_area = None

with st.form("form_cuadratura_adaptiva"):
    st.subheader("Parámetros de entrada")

    funcion_str = st.text_input(
        "Función f(x)",
        value="exp(-4*(x - 0.5)**2)",
        help="Usa sintaxis Python/SymPy, ej: exp(-4*(x - 0.5)**2), sin(x**2), sin(2*x) + 1.5",
    )

    col1, col2, col3, col4 = st.columns(4)
    with col1:
        a = st.number_input("Inicio (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Fin (b)", value=3.0, format="%.6g")
    with col3:
        tol = st.number_input("Error deseado (ε)", value=1e-3, min_value=1e-12, format="%.1e")
    with col4:
        max_prof = int(st.number_input("Profundidad máxima", value=10, min_value=1, max_value=16, step=1))

    mostrar_tarjetas = st.checkbox(
        "Mostrar tarjetas con los 5 datos dentro de cada nodo del árbol (recomendado para ≤ 31 nodos)",
        value=True,
    )

    calcular = st.form_submit_button("🚀 Calcular Integral y Construir Árbol", use_container_width=True)

    if calcular:
        try:
            f, expr = a_lambda(funcion_str)
            res = cuadratura_adaptiva(f, a, b, tol=tol, max_profundidad=max_prof)
            ref_exacta = integral_referencia(f, a, b)

            tarjetas_activas = mostrar_tarjetas and (len(res["nodos"]) <= 63)
            fig_arbol = _crear_grafica_arbol(res, mostrar_tarjetas=tarjetas_activas)
            fig_area = _crear_grafica_integral(res, f, expr)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Integral aproximada", f"{res['integral']:.8f}")
        if ref_exacta is not None:
            err_abs = abs(ref_exacta - res["integral"])
            c2.metric("Valor exacto (ref.)", f"{ref_exacta:.8f}")
            c3.metric("Error absoluto", f"{err_abs:.2e}")
        else:
            c2.metric("Error deseado ε", f"{res['tol']:.2e}")
            c3.metric("Evaluaciones de f(x)", f"{res['evaluaciones']}")
        c4.metric("Nodos / Hojas", f"{len(res['nodos'])} / {len(res['hojas'])}")

        if any(nd.limite_profundidad for nd in res["hojas"]):
            st.warning(
                f"Algunas ramas alcanzaron la profundidad máxima ({max_prof}) antes de cumplir el error deseado. "
                "Aumenta la profundidad máxima o revisa si hay discontinuidades."
            )

        if mostrar_tarjetas and len(res["nodos"]) > 63:
            st.info(
                f"El árbol tiene {len(res['nodos'])} nodos; para mantener la legibilidad se muestran los marcadores "
                "interactivos (pasa el cursor sobre cualquier nodo para ver sus 5 valores o consulta la tabla inferior)."
            )

        st.subheader("🌳 Árbol de Cuadratura Adaptativa")
        st.plotly_chart(fig_arbol, use_container_width=True)

        st.subheader("📈 Partición adaptativa sobre $f(x)$")
        st.plotly_chart(fig_area, use_container_width=True)

        tab_nodos, tab_hojas = st.tabs([
            f"Todos los nodos del árbol ({len(res['nodos'])})",
            f"Subintervalos hoja aceptados ({len(res['hojas'])})",
        ])
        with tab_nodos:
            st.dataframe(_formatear_df_nodos(res["df_nodos"]), use_container_width=True, hide_index=True)
        with tab_hojas:
            st.dataframe(_formatear_df_hojas(res["df_hojas"]), use_container_width=True, hide_index=True)
    else:
        st.error(f"Error al calcular la Cuadratura Adaptativa: {error_msg}")

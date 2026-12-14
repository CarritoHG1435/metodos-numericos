import numpy as np
import plotly.graph_objects as go

from edos.metodos.util_edos import expr_edo_a_html


def rango_y_seguro(*arreglos, min_span: float = 1.0, pad_frac: float = 0.16):
    """Calcula un rango vertical [y_min, y_max] seguro a partir de arreglos numéricos."""
    validos = []
    for arr in arreglos:
        if arr is None:
            continue
        a = np.asarray(arr, dtype=float).ravel()
        a = a[np.isfinite(a)]
        if a.size > 0:
            validos.append(a)

    if not validos:
        return [-2.0, 2.0]

    valores = np.concatenate(validos)
    y_min = float(np.min(valores))
    y_max = float(np.max(valores))
    amplitud = max(y_max - y_min, min_span)
    pad = pad_frac * amplitud
    return [y_min - pad, y_max + pad]


def crear_traza_campo_direcciones(
    f,
    t_min: float,
    t_max: float,
    y_min: float,
    y_max: float,
    nx: int = 20,
    ny: int = 18,
    escala_longitud: float = 0.68,
    color: str = "rgba(148, 163, 184, 0.55)",
    nombre: str = "Campo de direcciones normalizado",
):
    """
    Construye una traza única go.Scatter con segmentos normalizados en coordenadas visuales.

    La normalización compensa el cociente R_t / R_y entre rangos de ejes para que todos los
    segmentos tengan la misma longitud visual conservando la pendiente real dy/dt = f(t, y).
    """
    R_t = max(float(t_max) - float(t_min), 1e-9)
    R_y = max(float(y_max) - float(y_min), 1e-9)

    t_grid = np.linspace(t_min, t_max, int(nx))
    y_grid = np.linspace(y_min, y_max, int(ny))
    L = float(escala_longitud) / max(int(nx), int(ny))

    xs, ys = [], []
    for ti in t_grid:
        for yj in y_grid:
            try:
                m = float(f(float(ti), float(yj)))
            except Exception:
                continue
            if not np.isfinite(m):
                continue

            m_vis = m * (R_t / R_y)
            norma = float(np.hypot(1.0, m_vis))
            if norma == 0.0 or not np.isfinite(norma):
                continue

            dt = 0.5 * L * R_t * (1.0 / norma)
            dy = 0.5 * L * R_y * (m_vis / norma)
            xs.extend([ti - dt, ti + dt, None])
            ys.extend([yj - dy, yj + dy, None])

    return go.Scatter(
        x=xs,
        y=ys,
        mode="lines",
        name=nombre,
        line=dict(color=color, width=1.4),
        hoverinfo="skip",
    )


def _estilo_layout_oscuro(fig: go.Figure, titulo: str, x_label: str = "t", y_label: str = "y"):
    fig.update_layout(
        title=dict(text=titulo, font=dict(color="white", size=17), x=0.5, xanchor="center"),
        paper_bgcolor="#0e1117",
        plot_bgcolor="#262730",
        font=dict(color="white"),
        hovermode="closest",
        xaxis=dict(
            title=x_label,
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
            title=y_label,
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
        margin=dict(l=45, r=40, t=60, b=50),
    )
    return fig


def crear_figura_edo(
    t_vals,
    w_vals,
    f=None,
    expr=None,
    nombre_metodo: str = "Aproximación",
    t_ref=None,
    y_ref=None,
    mostrar_campo: bool = True,
    trazas_extra=None,
):
    """
    Crea la gráfica Plotly estándar para EDOs escalares de primer orden y' = f(t, y),
    superponiendo el campo de direcciones normalizado y la trayectoria aproximada.
    """
    t_arr = np.asarray(t_vals, dtype=float)
    w_arr = np.asarray(w_vals, dtype=float)

    t_min = float(np.min(t_arr))
    t_max = float(np.max(t_arr))
    pad_t = max(0.05 * (t_max - t_min), 0.05)
    y_min, y_max = rango_y_seguro(w_arr, y_ref)

    fig = go.Figure()

    if mostrar_campo and f is not None:
        fig.add_trace(
            crear_traza_campo_direcciones(
                f,
                t_min - pad_t,
                t_max + pad_t,
                y_min,
                y_max,
            )
        )

    if t_ref is not None and y_ref is not None:
        fig.add_trace(
            go.Scatter(
                x=t_ref,
                y=y_ref,
                mode="lines",
                name="Referencia / Exacta",
                line=dict(color="#FF4B4B", width=2.2, dash="dash"),
            )
        )

    if trazas_extra:
        for traza in trazas_extra:
            fig.add_trace(traza)

    fig.add_trace(
        go.Scatter(
            x=t_arr,
            y=w_arr,
            mode="lines+markers",
            name=nombre_metodo,
            line=dict(color="#00C0F2", width=2.5),
            marker=dict(color="#00F2A9", size=7, line=dict(color="white", width=1)),
            hovertemplate="t: %{x:.6g}<br>w: %{y:.6g}<extra></extra>",
        )
    )

    titulo = f"{expr_edo_a_html(expr)}  —  <i>{nombre_metodo}</i>" if expr is not None else nombre_metodo
    _estilo_layout_oscuro(fig, titulo, x_label="t", y_label="y(t)")
    fig.update_xaxes(range=[t_min - pad_t, t_max + pad_t])
    fig.update_yaxes(range=[y_min, y_max])
    return fig


def crear_figura_sistema_edos(
    t_vals,
    U,
    nombres_vars=None,
    titulo: str = "Solución numérica — EDO de Orden n / Sistema",
):
    """Grafica todas las variables de estado u_1(t), ..., u_n(t) respecto al tiempo t."""
    t_arr = np.asarray(t_vals, dtype=float)
    U_arr = np.asarray(U, dtype=float)
    colores = ["#00C0F2", "#00F2A9", "#FFD166", "#FF4B4B", "#C084FC", "#FFA500"]

    if nombres_vars is None:
        nombres_vars = [f"u_{j + 1}(t)" for j in range(U_arr.shape[1])]

    fig = go.Figure()
    for j, nombre in enumerate(nombres_vars):
        fig.add_trace(
            go.Scatter(
                x=t_arr,
                y=U_arr[:, j],
                mode="lines+markers" if len(t_arr) <= 60 else "lines",
                name=nombre,
                line=dict(color=colores[j % len(colores)], width=2.4),
                marker=dict(size=5),
            )
        )

    _estilo_layout_oscuro(fig, titulo, x_label="t", y_label="Variables de estado")
    fig.update_yaxes(range=rango_y_seguro(U_arr))
    return fig


def crear_figura_pasos_rkf45(t_vals, pasos_h, h_max: float = None):
    """Grafica la evolución del tamaño de paso adaptativo h_i a lo largo de [a, b]."""
    t_arr = np.asarray(t_vals, dtype=float)
    h_arr = np.asarray(pasos_h, dtype=float)
    t_medios = 0.5 * (t_arr[:-1] + t_arr[1:])

    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=t_medios,
            y=h_arr,
            mode="lines+markers",
            name="Paso aceptado hᵢ",
            line=dict(color="#FFD166", width=2.3),
            marker=dict(color="#00F2A9", size=8, line=dict(color="white", width=1)),
            hovertemplate="t medio: %{x:.5g}<br>hᵢ: %{y:.6g}<extra></extra>",
        )
    )
    if h_max is not None:
        fig.add_trace(
            go.Scatter(
                x=[float(t_arr[0]), float(t_arr[-1])],
                y=[float(h_max), float(h_max)],
                mode="lines",
                name=f"h_max = {h_max:g}",
                line=dict(color="rgba(255, 75, 75, 0.7)", width=1.6, dash="dash"),
            )
        )
    _estilo_layout_oscuro(fig, "Evolución del tamaño de paso adaptativo hᵢ (RKF45)", x_label="t", y_label="hᵢ")
    fig.update_yaxes(range=rango_y_seguro(h_arr, [0.0, h_max] if h_max is not None else [0.0], min_span=1e-4))
    return fig


def crear_figura_plano_fase(
    u1_vals,
    u2_vals,
    nombre_trayectoria: str = "Trayectoria fase (y, y')",
    etiqueta_x: str = "y(t)",
    etiqueta_y: str = "y'(t)",
    campo_autonomo=None,
    mostrar_campo: bool = True,
):
    """
    Grafica el retrato fase (u_1 vs u_2) para EDOs de segundo orden o sistemas 2D.
    Si campo_autonomo(u1, u2) -> (du1, du2) se proporciona y mostrar_campo=True,
    superpone el campo vectorial normalizado compensando la escala de los ejes.
    """
    u1_arr = np.asarray(u1_vals, dtype=float)
    u2_arr = np.asarray(u2_vals, dtype=float)

    x_min, x_max = rango_y_seguro(u1_arr, min_span=0.5, pad_frac=0.18)
    y_min, y_max = rango_y_seguro(u2_arr, min_span=0.5, pad_frac=0.18)

    fig = go.Figure()

    if mostrar_campo and campo_autonomo is not None:
        R_x = max(x_max - x_min, 1e-9)
        R_y = max(y_max - y_min, 1e-9)
        nx, ny = 18, 16
        L = 0.65 / max(nx, ny)
        xs, ys = [], []
        for vx in np.linspace(x_min, x_max, nx):
            for vy in np.linspace(y_min, y_max, ny):
                try:
                    du1, du2 = campo_autonomo(float(vx), float(vy))
                except Exception:
                    continue
                if not (np.isfinite(du1) and np.isfinite(du2)):
                    continue
                dx_v = du1 / R_x
                dy_v = du2 / R_y
                norma = float(np.hypot(dx_v, dy_v))
                if norma < 1e-12 or not np.isfinite(norma):
                    continue
                step_x = 0.5 * L * R_x * (dx_v / norma)
                step_y = 0.5 * L * R_y * (dy_v / norma)
                xs.extend([vx - step_x, vx + step_x, None])
                ys.extend([vy - step_y, vy + step_y, None])
        fig.add_trace(
            go.Scatter(
                x=xs,
                y=ys,
                mode="lines",
                name="Campo vectorial fase normalizado",
                line=dict(color="rgba(148, 163, 184, 0.55)", width=1.4),
                hoverinfo="skip",
            )
        )

    fig.add_trace(
        go.Scatter(
            x=u1_arr,
            y=u2_arr,
            mode="lines+markers" if len(u1_arr) <= 80 else "lines",
            name=nombre_trayectoria,
            line=dict(color="#00C0F2", width=2.4),
            marker=dict(color="#00F2A9", size=5),
        )
    )
    fig.add_trace(
        go.Scatter(
            x=[u1_arr[0]],
            y=[u2_arr[0]],
            mode="markers",
            name="Condición inicial",
            marker=dict(color="#FFD166", size=11, symbol="diamond", line=dict(color="white", width=1.2)),
        )
    )

    _estilo_layout_oscuro(fig, f"Plano Fase — {etiqueta_y} vs {etiqueta_x}", x_label=etiqueta_x, y_label=etiqueta_y)
    fig.update_xaxes(range=[x_min, x_max])
    fig.update_yaxes(range=[y_min, y_max])
    return fig

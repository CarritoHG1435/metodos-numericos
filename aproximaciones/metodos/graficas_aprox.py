"""Gráficas Plotly compartidas para Aproximación por Mínimos Cuadrados."""

import numpy as np
import plotly.graph_objects as go


def _rango_seguro(*arreglos, min_span: float = 1.0, pad_frac: float = 0.16):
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
    vals = np.concatenate(validos)
    lo, hi = float(np.min(vals)), float(np.max(vals))
    span = max(hi - lo, min_span)
    pad = pad_frac * span
    return [lo - pad, hi + pad]


def _aplicar_estilo_oscuro(fig: go.Figure, titulo: str, x_label: str = "x", y_label: str = "y"):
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


def crear_grafica_ajuste_discreto(
    xs,
    ys,
    f_modelo,
    titulo: str,
    nombre_modelo: str = "Curva de ajuste",
    mostrar_residuos: bool = True,
    x_eval=None,
    y_eval=None,
    x_min_clip=None,
    xlabel: str = "x",
    ylabel: str = "y",
):
    """
    Grafica datos discretos (x_i, y_i), la función ajustada y los segmentos verticales
    de residuo (y_i - g(x_i)) al estilo de la figura del apunte.
    """
    x_arr = np.asarray(xs, dtype=float)
    y_arr = np.asarray(ys, dtype=float)

    x_lo = float(np.min(x_arr))
    x_hi = float(np.max(x_arr))
    if x_eval is not None:
        x_lo = min(x_lo, float(x_eval))
        x_hi = max(x_hi, float(x_eval))

    amplitud_x = max(x_hi - x_lo, 1.0)
    pad_x = 0.12 * amplitud_x
    grid_lo = x_lo - pad_x
    if x_min_clip is not None:
        grid_lo = max(grid_lo, float(x_min_clip))
    grid_hi = x_hi + pad_x

    x_grid = np.linspace(grid_lo, grid_hi, 450)
    y_grid = np.asarray(f_modelo(x_grid), dtype=float)
    if y_grid.ndim == 0:
        y_grid = np.full_like(x_grid, float(y_grid), dtype=float)

    y_pred = np.asarray(f_modelo(x_arr), dtype=float)
    if y_pred.ndim == 0:
        y_pred = np.full_like(x_arr, float(y_pred), dtype=float)

    fig = go.Figure()

    # Residuos verticales (y_i - y_pred_i)
    if mostrar_residuos:
        xr, yr = [], []
        for xi, yi, ypi in zip(x_arr, y_arr, y_pred):
            if np.isfinite(yi) and np.isfinite(ypi):
                xr.extend([float(xi), float(xi), None])
                yr.extend([float(yi), float(ypi), None])
        fig.add_trace(
            go.Scatter(
                x=xr,
                y=yr,
                mode="lines",
                name="Residuos (yᵢ − ŷᵢ)",
                line=dict(color="#FFD166", width=1.6, dash="dot"),
                hoverinfo="skip",
            )
        )

    # Curva ajustada
    fig.add_trace(
        go.Scatter(
            x=x_grid,
            y=y_grid,
            mode="lines",
            name=nombre_modelo,
            line=dict(color="#FF4B4B", width=2.6),
        )
    )

    # Puntos de datos
    hovers = [
        f"Punto {i + 1}<br>{xlabel}: {xi:.6g}<br>{ylabel}: {yi:.6g}<br>"
        f"Ajuste: {ypi:.6g}<br>Residuo: {yi - ypi:+.3e}"
        for i, (xi, yi, ypi) in enumerate(zip(x_arr, y_arr, y_pred))
    ]
    fig.add_trace(
        go.Scatter(
            x=x_arr,
            y=y_arr,
            mode="markers",
            name="Datos (xᵢ, yᵢ)",
            marker=dict(color="#00C0F2", size=10, line=dict(color="white", width=1.1)),
            hovertext=hovers,
            hoverinfo="text",
        )
    )

    # Punto evaluado opcional
    if x_eval is not None and y_eval is not None and np.isfinite(y_eval):
        fig.add_trace(
            go.Scatter(
                x=[float(x_eval)],
                y=[float(y_eval)],
                mode="markers",
                name=f"Evaluación ({float(x_eval):g}, {float(y_eval):.4g})",
                marker=dict(color="#00F2A9", size=12, symbol="diamond", line=dict(color="white", width=1.2)),
            )
        )

    _aplicar_estilo_oscuro(fig, titulo, x_label=xlabel, y_label=ylabel)
    fig.update_xaxes(range=[grid_lo, grid_hi])
    fig.update_yaxes(range=_rango_seguro(y_arr, y_grid, [y_eval] if y_eval is not None else None))
    return fig


def crear_grafica_ajuste_continuo(f, p_fn, a: float, b: float, titulo: str, grado: int):
    """Grafica f(x) frente al polinomio P_n(x) en [a, b] sombreando la diferencia."""
    x_grid = np.linspace(float(a), float(b), 500)
    y_f = np.asarray(f(x_grid), dtype=float)
    y_p = np.asarray(p_fn(x_grid), dtype=float)
    if y_f.ndim == 0:
        y_f = np.full_like(x_grid, float(y_f))
    if y_p.ndim == 0:
        y_p = np.full_like(x_grid, float(y_p))

    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=x_grid,
            y=y_f,
            mode="lines",
            name="f(x) original",
            line=dict(color="#FF4B4B", width=2.6),
        )
    )
    fig.add_trace(
        go.Scatter(
            x=x_grid,
            y=y_p,
            mode="lines",
            fill="tonexty",
            fillcolor="rgba(0, 192, 242, 0.18)",
            name=f"P_{grado}(x) mínimos cuadrados",
            line=dict(color="#00C0F2", width=2.6, dash="dash"),
        )
    )

    _aplicar_estilo_oscuro(fig, titulo, x_label="x", y_label="y")
    pad_x = max(0.03 * (b - a), 0.02)
    fig.update_xaxes(range=[a - pad_x, b + pad_x])
    fig.update_yaxes(range=_rango_seguro(y_f, y_p))
    return fig

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from edos.metodos.graficas_edos import crear_figura_edo, crear_figura_pasos_rkf45
from edos.metodos.metodo_rkf45 import resolver_rkf45
from edos.metodos.util_edos import (
    cargar_doc_edo,
    parsear_edo_1er_orden,
    parsear_solucion_exacta,
    solucion_referencia_rk4,
)


def _construir_df_rkf45(res, y_ex_fn=None, t_rk4=None, y_rk4=None, etiqueta_comp="y(tᵢ) exacta"):
    """Formatea la tabla completa de intentos (aceptados y rechazados) de RKF45."""
    filas = []
    for fila in res["tabla"]:
        ti = fila["t_i"]
        registro = {
            "Paso": fila["paso"],
            "tᵢ": f"{ti:.7f}",
            "h usado": f"{fila['h']:.6f}" if np.isfinite(fila["h"]) else "—",
            "w (RK4)": f"{fila['w_rk4']:.7f}",
            "w̃ (RK5)": f"{fila['w_rk5']:.7f}" if np.isfinite(fila["w_rk5"]) else "—",
            "R = |w̃−w|/h": f"{fila['R']:.3e}" if np.isfinite(fila["R"]) else "—",
            "q": f"{fila['q']:.4f}" if np.isfinite(fila["q"]) else "—",
            "Estado": fila["estado"],
        }
        if fila["estado"] != "Rechazado":
            y_val = None
            if y_ex_fn is not None:
                y_val = float(y_ex_fn(ti))
            elif t_rk4 is not None and y_rk4 is not None:
                y_val = float(np.interp(ti, t_rk4, y_rk4))
            if y_val is not None and np.isfinite(y_val):
                err = abs(y_val - fila["w_rk4"])
                registro[etiqueta_comp] = f"{y_val:.7f}"
                registro["Error absoluto"] = f"{err:.2e}" if err > 0 else "0"
        elif y_ex_fn is not None or (t_rk4 is not None and y_rk4 is not None):
            registro[etiqueta_comp] = "—"
            registro["Error absoluto"] = "—"
        filas.append(registro)
    return pd.DataFrame(filas)


st.title("📐 EDOs — Método de Runge-Kutta-Fehlberg (RKF45)")
st.markdown(
    "Ajusta dinámicamente el paso $h$ evaluando un par embebido **RK4/RK5** en 6 etapas para mantener "
    "el error local $R = \\frac{|\\tilde{w}_{i+1} - w_{i+1}|}{h} \\le \\varepsilon$."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_edo("rkf45.md"))

valido = False
error_msg = None
res = None
fig = None
fig_h = None
df_tabla = None
y_comp_nodos = None
es_exacta = False

with st.form("form_rkf45"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Ecuación diferencial y' = f(t, y)",
        value="y - t**2 + 1",
        help="Usa variables 't' y 'y'. Ejemplo: y - t**2 + 1",
    )
    col1, col2, col3 = st.columns(3)
    with col1:
        a = st.number_input("Inicio (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Fin (b)", value=2.0, format="%.6g")
    with col3:
        y0 = st.number_input("Condición inicial y(a)", value=0.5, format="%.6g")

    c4, c5, c6 = st.columns(3)
    with c4:
        tol = st.number_input("Tolerancia (ε)", value=1e-5, min_value=1e-12, format="%.2e")
    with c5:
        h_max = st.number_input("Paso máximo (h_max)", value=0.25, min_value=1e-6, format="%.6g")
    with c6:
        h_min = st.number_input("Paso mínimo (h_min)", value=1e-5, min_value=1e-12, format="%.2e")

    sol_exacta_str = st.text_input(
        "Solución analítica exacta y(t) (opcional, para calcular error exacto)",
        value="",
        placeholder="Ej: (t + 1)**2 - 0.5*exp(t)",
        help="Déjalo vacío para comparar automáticamente con una curva de referencia RK4 fina.",
    )

    o1, o2 = st.columns(2)
    with o1:
        mostrar_campo = st.checkbox("Mostrar campo de direcciones normalizado", value=True)
    with o2:
        mostrar_ref = st.checkbox("Mostrar curva exacta / referencia", value=True)

    calcular = st.form_submit_button("🚀 Calcular (RKF45)", use_container_width=True)

    if calcular:
        try:
            f, expr = parsear_edo_1er_orden(funcion_str)
            res = resolver_rkf45(f, a, b, y0, tol=tol, h_max=h_max, h_min=h_min)

            t_ref, y_ref = None, None
            t_rk4, y_rk4 = None, None
            y_ex_fn, _ = parsear_solucion_exacta(sol_exacta_str)
            if y_ex_fn is not None:
                es_exacta = True
                etiqueta_comp = "y(tᵢ) exacta"
                t_dense = np.linspace(float(a), float(b), 400)
                y_dense = y_ex_fn(t_dense)
                y_comp_nodos = y_ex_fn(res["t"])
                if not np.all(np.isfinite(y_comp_nodos)):
                    raise ValueError("La solución exacta proporcionada produjo valores no finitos en [a, b].")
                if mostrar_ref:
                    t_ref, y_ref = t_dense, y_dense
            else:
                etiqueta_comp = "y(tᵢ) ref. (RK4)"
                t_rk4, y_rk4 = solucion_referencia_rk4(f, a, b, y0, n_pasos=1200)
                if t_rk4 is not None and y_rk4 is not None:
                    y_comp_nodos = np.interp(res["t"], t_rk4, y_rk4)
                    if mostrar_ref:
                        t_ref, y_ref = t_rk4, y_rk4

            traza_inicial = go.Scatter(
                x=[float(res["t"][0])],
                y=[float(res["w"][0])],
                mode="markers",
                name="Condición inicial (a, y₀)",
                marker=dict(color="#FFD166", size=12, symbol="diamond", line=dict(color="white", width=1.2)),
            )

            fig = crear_figura_edo(
                res["t"],
                res["w"],
                f=f,
                expr=expr,
                nombre_metodo=f"RKF45 (ε = {res['tol']:.1e})",
                t_ref=t_ref,
                y_ref=y_ref,
                mostrar_campo=mostrar_campo,
                trazas_extra=[traza_inicial],
            )
            fig_h = crear_figura_pasos_rkf45(res["t"], res["pasos_h"], h_max=res["h_max"])
            df_tabla = _construir_df_rkf45(
                res, y_ex_fn=y_ex_fn, t_rk4=t_rk4, y_rk4=y_rk4, etiqueta_comp=etiqueta_comp
            )
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        n_aceptados = len(res["t"]) - 1
        c1, c2, c3, c4 = st.columns(4)
        c1.metric(f"Aproximación final w_{n_aceptados}", f"{res['w'][-1]:.7f}")
        c2.metric("Pasos aceptados · Rechazos", f"{n_aceptados}  (rechazos: {res['rechazos']})")

        if y_comp_nodos is not None and np.isfinite(y_comp_nodos[-1]):
            err_final = abs(float(y_comp_nodos[-1]) - float(res["w"][-1]))
            err_max = float(np.max(np.abs(y_comp_nodos - res["w"])))
            c3.metric("y(b) exacta" if es_exacta else "y(b) ref. (RK4)", f"{float(y_comp_nodos[-1]):.7f}")
            c4.metric("Error absoluto en b", f"{err_final:.2e}", delta=f"Máx: {err_max:.2e}", delta_color="off")
        else:
            c3.metric("h mínimo usado", f"{float(np.min(res['pasos_h'])):.6g}")
            c4.metric("Tolerancia ε", f"{res['tol']:.2e}")

        st.latex(
            rf"R = \frac{{|\tilde{{w}}_{{i+1}} - w_{{i+1}}|}}{{h}} \le \varepsilon = {res['tol']:.2e}, "
            rf"\qquad q = 0.84\,\sqrt[4]{{\frac{{\varepsilon}}{{R}}}}, \qquad h_{{\text{{nuevo}}}} = q\,h"
        )

        st.subheader("Registro paso a paso (aceptados y rechazados)")
        st.dataframe(df_tabla, use_container_width=True, hide_index=True)

        st.plotly_chart(fig, use_container_width=True)
        st.plotly_chart(fig_h, use_container_width=True)
    else:
        st.error(f"Error al calcular RKF45: {error_msg}")

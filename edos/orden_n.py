import numpy as np
import pandas as pd
import streamlit as st
import sympy as sp

from edos.metodos.graficas_edos import crear_figura_plano_fase, crear_figura_sistema_edos
from edos.metodos.metodo_orden_n import resolver_edo_orden_n
from edos.metodos.util_edos import (
    cargar_doc_edo,
    parsear_edo_orden_n,
    parsear_solucion_exacta,
)


def _sistema_latex(orden: int, expr_F) -> str:
    lineas = [rf"u_{{{k}}}' = u_{{{k + 1}}}" for k in range(1, orden)]
    lineas.append(rf"u_{{{orden}}}' = {sp.latex(expr_F)}")
    cuerpo = r" \\ ".join(lineas)
    return rf"\begin{{cases}} {cuerpo} \end{{cases}}"


def _construir_df_orden_n(res, y_exacta_nodos=None):
    filas = []
    for idx, fila in enumerate(res["tabla"]):
        registro = {"i": fila["i"], "tᵢ": f"{fila['t_i']:.6g}"}
        for col in res["columnas_estado"]:
            registro[col] = f"{fila[col]:.6f}"
        if y_exacta_nodos is not None and np.isfinite(y_exacta_nodos[idx]):
            err = abs(float(y_exacta_nodos[idx]) - fila[res["columnas_estado"][0]])
            registro["y(tᵢ) exacta"] = f"{float(y_exacta_nodos[idx]):.6f}"
            registro["Error en y"] = f"{err:.2e}" if err > 0 else "0"
        filas.append(registro)
    return pd.DataFrame(filas)


st.title("📐 EDOs de Orden n (Sistemas de EDOs)")
st.markdown(
    "Reduce una EDO explícita $y^{(n)} = F(t, y, y', \\dots, y^{(n-1)})$ al sistema equivalente de $n$ "
    "ecuaciones de primer orden $\\mathbf{u}' = \\mathbf{f}(t, \\mathbf{u})$ y lo resuelve vectorialmente."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_edo("orden_n.md"))

c_top1, c_top2 = st.columns([0.35, 0.65])
with c_top1:
    orden = int(st.number_input("Orden de la EDO (n)", value=2, min_value=2, max_value=5, step=1))
with c_top2:
    modo_particion = st.radio(
        "Definir la malla de [a, b] por:",
        ["Número de subintervalos (N)", "Tamaño de paso (h)"],
        horizontal=True,
    )

valido = False
error_msg = None
res = None
expr_F = None
fig_tiempo = None
fig_fase = None
df_tabla = None
y_ex_nodos = None

with st.form("form_orden_n"):
    st.subheader("Parámetros de entrada")
    default_expr = "-9.81 * sin(y)" if orden == 2 else "-y"
    funcion_str = st.text_input(
        f"Ecuación y^({orden}) = F(t, y, y', ...)",
        value=default_expr,
        help="Admite primas y multiplicación implícita: 't', 'y', y'/yp/y1, y''/ypp/y2, u1..un. Ej: cos(t) - 0.4y' - 4y",
    )
    col1, col2, col3, col4 = st.columns(4)
    with col1:
        a = st.number_input("Inicio (a)", value=0.0, format="%.6g")
    with col2:
        b = st.number_input("Fin (b)", value=5.0, format="%.6g")
    with col3:
        if modo_particion == "Número de subintervalos (N)":
            n_input = int(st.number_input("Subintervalos (N)", value=50, min_value=2, max_value=2000, step=1))
            h_input = None
        else:
            h_input = st.number_input("Tamaño de paso (h)", value=0.1, min_value=1e-5, format="%.6g")
            n_input = None
    with col4:
        metodo = st.selectbox(
            "Método vectorial",
            ["rk4", "euler"],
            index=0,
            format_func=lambda m: "RK4 vectorial O(h^4)" if m == "rk4" else "Euler vectorial O(h)",
        )

    st.markdown("**Condiciones iniciales en $t = a$:**")
    cols_ci = st.columns(orden)
    condiciones = []
    for k in range(orden):
        etiqueta = "y(a)" if k == 0 else ("y'(a)" if k == 1 else f"y^({k})(a)")
        valor_def = 0.5 if k == 0 else 0.0
        with cols_ci[k]:
            condiciones.append(st.number_input(etiqueta, value=valor_def, format="%.6g", key=f"ci_{orden}_{k}"))

    sol_exacta_str = st.text_input(
        "Solución analítica exacta y(t) (opcional, para comparar error en y = u₁)",
        value="",
        placeholder="Ej: cos(2*t) para y'' = -4*y con y(0)=1, y'(0)=0",
    )

    mostrar_campo_fase = True
    if orden == 2:
        mostrar_campo_fase = st.checkbox(
            "Mostrar campo vectorial normalizado en el plano fase (si el sistema es autónomo)",
            value=True,
        )

    calcular = st.form_submit_button("🚀 Resolver Sistema / Orden n", use_container_width=True)

    if calcular:
        try:
            F_num, expr_F, _ = parsear_edo_orden_n(funcion_str, orden)
            res = resolver_edo_orden_n(
                F_num, orden, a, b, condiciones, h=h_input, n=n_input, metodo=metodo
            )

            y_ex_fn, _ = parsear_solucion_exacta(sol_exacta_str)
            if y_ex_fn is not None:
                y_ex_nodos = y_ex_fn(res["t"])
                if not np.all(np.isfinite(y_ex_nodos)):
                    raise ValueError("La solución exacta proporcionada produjo valores no finitos en [a, b].")

            nombres = ["y(t)" if k == 0 else ("y'(t)" if k == 1 else f"y^({k})(t)") for k in range(orden)]
            metodo_lbl = "RK4 vectorial" if metodo == "rk4" else "Euler vectorial"
            fig_tiempo = crear_figura_sistema_edos(
                res["t"],
                res["U"],
                nombres_vars=nombres,
                titulo=f"Evolución temporal — EDO de orden {orden} ({metodo_lbl}, h = {res['h']:.6g})",
            )

            if orden == 2:
                es_autonomo = sp.Symbol("t") not in expr_F.free_symbols
                campo_fase = (lambda u1, u2: (u2, F_num(0.0, [u1, u2]))) if es_autonomo else None
                fig_fase = crear_figura_plano_fase(
                    res["U"][:, 0],
                    res["U"][:, 1],
                    campo_autonomo=campo_fase,
                    mostrar_campo=mostrar_campo_fase and es_autonomo,
                )

            df_tabla = _construir_df_orden_n(res, y_exacta_nodos=y_ex_nodos)
            valido = True
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("y(b) aproximado (u₁)", f"{res['U'][-1, 0]:.6f}")
        c2.metric("y'(b) aproximado (u₂)", f"{res['U'][-1, 1]:.6f}")
        c3.metric("Paso h · Pasos N", f"{res['h']:.6g}  ({res['n']} pasos)")
        if y_ex_nodos is not None:
            err_b = abs(float(y_ex_nodos[-1]) - float(res["U"][-1, 0]))
            c4.metric("Error absoluto en y(b)", f"{err_b:.2e}")
        else:
            c4.metric("Método vectorial", "RK4 O(h^4)" if res["metodo"] == "rk4" else "Euler O(h)")

        st.subheader("Sistema equivalente de primer orden")
        st.latex(_sistema_latex(res["orden"], expr_F))

        st.subheader("Tabla de estados paso a paso")
        st.dataframe(df_tabla, use_container_width=True, hide_index=True)

        st.plotly_chart(fig_tiempo, use_container_width=True)
        if fig_fase is not None:
            st.plotly_chart(fig_fase, use_container_width=True)
    else:
        st.error(f"Error al resolver EDO de orden {orden}: {error_msg}")

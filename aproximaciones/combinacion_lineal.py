import pandas as pd
import streamlit as st
import sympy as sp

from aproximaciones._ui_puntos import editor_puntos_xy
from aproximaciones.metodos.graficas_aprox import crear_grafica_ajuste_discreto
from aproximaciones.metodos.metodo_combinacion_lineal import aproximacion_combinacion_lineal
from aproximaciones.metodos.util_aprox import (
    cargar_doc_aprox,
    expr_aprox_a_html,
    extraer_xy_desde_df,
    parsear_escalar_opcional,
)

PLANTILLAS = {
    "Trigonométrica: 1, sin(x), cos(x)": {
        "base": "1; sin(x); cos(x)",
        "xs": [0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
        "ys": [1.1, 2.8, 2.7, 1.2, -0.3, -0.8],
    },
    "Exponencial + lineal: 1, x, exp(-x)": {
        "base": "1; x; exp(-x)",
        "xs": [0.0, 0.5, 1.0, 1.5, 2.0, 3.0],
        "ys": [2.9, 2.1, 1.8, 1.7, 1.9, 2.6],
    },
    "Base polinomial: 1, x, x^2": {
        "base": "1; x; x^2",
        "xs": [0.0, 0.25, 0.5, 0.75, 1.0],
        "ys": [1.0, 1.284, 1.6487, 2.117, 2.7183],
    },
}

st.title("📈 Combinación Lineal de Funciones l.i.")
st.markdown(
    "Ajusta $g(x) = \\sum_{j=0}^n a_j\\,z_j(x)$ para un conjunto arbitrario de funciones linealmente independientes "
    "$z_0(x), \\dots, z_n(x)$ resolviendo las ecuaciones normales matriciales $Z^T Z A = Z^T Y$."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_aprox("combinacion_lineal.md"))

if "aprox_comblin_base" not in st.session_state:
    st.session_state["aprox_comblin_base"] = "1; sin(x); cos(x)"

c_pre, c_btn = st.columns([0.72, 0.28], vertical_alignment="bottom")
with c_pre:
    plantilla_sel = st.selectbox(
        "Cargar una plantilla de ejemplo (opcional)",
        list(PLANTILLAS.keys()),
        key="aprox_comblin_plantilla",
    )
with c_btn:
    if st.button("📋 Aplicar plantilla", use_container_width=True, key="aprox_comblin_aplicar"):
        datos_p = PLANTILLAS[plantilla_sel]
        st.session_state["aprox_comblin_base"] = datos_p["base"]
        st.session_state["aprox_comblin_df"] = pd.DataFrame(
            {"x": [float(v) for v in datos_p["xs"]], "y": [float(v) for v in datos_p["ys"]]}
        )
        st.session_state["aprox_comblin_ver"] = st.session_state.get("aprox_comblin_ver", 0) + 1
        st.rerun()

funciones_texto = st.text_input(
    "Funciones base z₀(x), z₁(x), ..., zₙ(x) separadas por punto y coma ';'",
    key="aprox_comblin_base",
    help="Ejemplos: '1; sin(x); cos(x)', '1; x; exp(-x)', '1; ln(x); x^2'. También se admite coma ',' si no hay ';'.",
)

df_actual = editor_puntos_xy(
    "aprox_comblin",
    xs_default=[0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
    ys_default=[1.1, 2.8, 2.7, 1.2, -0.3, -0.8],
    min_puntos=2,
)

col_eval, col_opt = st.columns([0.6, 0.4], vertical_alignment="bottom")
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar g(x) en un punto x* (opcional)",
        value="",
        placeholder="Ej: 1.5",
        key="aprox_comblin_x_eval",
    )
with col_opt:
    mostrar_residuos = st.checkbox(
        "Mostrar residuos verticales",
        value=True,
        key="aprox_comblin_residuos",
    )

calcular = st.button(
    "🚀 Resolver ZᵀZ·A = ZᵀY",
    type="primary",
    use_container_width=True,
    key="aprox_comblin_calc",
)

if calcular:
    st.divider()
    try:
        separador = ";" if ";" in funciones_texto else ","
        lista_base = [s.strip() for s in funciones_texto.split(separador) if s.strip()]
        xs, ys = extraer_xy_desde_df(df_actual)

        res = aproximacion_combinacion_lineal(xs, ys, lista_base)

        x_eval = parsear_escalar_opcional(x_eval_str)
        y_eval = float(res["f_modelo"](x_eval)) if x_eval is not None else None

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Error cuadrático E", f"{res['E']:.6g}")
        c2.metric("RMSE", f"{res['rmse']:.6g}")
        c3.metric("Coeficiente R²", f"{res['r2']:.6f}")
        c4.metric(
            "Rango(Z) · κ(ZᵀZ)",
            f"{res['rango']}/{res['num_funciones']}",
            delta=f"κ = {res['condicion']:.2e}",
            delta_color="off",
        )

        st.subheader("Combinación lineal obtenida")
        st.latex(rf"g(x) = {sp.latex(res['g_sympy'])}")

        if x_eval is not None and y_eval is not None:
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$g({x_eval:g}) = {y_eval:.6f}$**")

        fig = crear_grafica_ajuste_discreto(
            xs,
            ys,
            res["f_modelo"],
            titulo=expr_aprox_a_html(res["g_sympy"], lhs="g(x)"),
            nombre_modelo="Modelo g(x)",
            mostrar_residuos=mostrar_residuos,
            x_eval=x_eval,
            y_eval=y_eval,
        )
        st.plotly_chart(fig, use_container_width=True)

        with st.expander("📐 Ver matriz de diseño Z (m × (n + 1))"):
            st.dataframe(res["df_Z"], use_container_width=True)

        with st.expander("🧮 Ver sistema normal ZᵀZ·A = ZᵀY y coeficientes A", expanded=True):
            st.dataframe(res["df_normal"], use_container_width=True)
            df_coef = pd.DataFrame(
                {
                    "Coeficiente": [f"a_{j}" for j in range(res["num_funciones"])],
                    "Función base zⱼ(x)": res["funciones_str"],
                    "Valor": res["coeficientes"],
                }
            )
            st.dataframe(df_coef, use_container_width=True, hide_index=True)

        st.subheader("Tabla de valores ajustados y residuos")
        st.dataframe(res["df_tabla"], use_container_width=True, hide_index=True)
    except Exception as exc:
        st.error(f"Error al calcular la combinación lineal: {exc}")

import streamlit as st
import sympy as sp

from aproximaciones._ui_puntos import editor_puntos_xy
from aproximaciones.metodos.graficas_aprox import crear_grafica_ajuste_discreto
from aproximaciones.metodos.metodo_lineal import aproximacion_lineal
from aproximaciones.metodos.util_aprox import (
    cargar_doc_aprox,
    expr_aprox_a_html,
    extraer_xy_desde_df,
    parsear_escalar_opcional,
)

st.title("📈 Aproximación Lineal (Mínimos Cuadrados)")
st.markdown(
    "Ajusta la recta $P_1(x) = a_0 + a_1 x$ que minimiza el error cuadrático total "
    "$E(a_0, a_1) = \\sum_{i=1}^m [y_i - (a_0 + a_1 x_i)]^2$ resolviendo el sistema normal $2 \\times 2$."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_aprox("lineal.md"))

df_actual = editor_puntos_xy(
    "aprox_lineal",
    xs_default=[1.0, 2.0, 3.0, 4.0, 5.0],
    ys_default=[1.3, 3.5, 4.2, 5.0, 7.0],
    min_puntos=2,
)

col_eval, col_opt = st.columns([0.6, 0.4], vertical_alignment="bottom")
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar P₁(x) en un punto x* (opcional)",
        value="",
        placeholder="Ej: 2.5",
        key="aprox_lineal_x_eval",
    )
with col_opt:
    mostrar_residuos = st.checkbox(
        "Mostrar residuos verticales (yᵢ − P₁(xᵢ))",
        value=True,
        key="aprox_lineal_residuos",
    )

calcular = st.button(
    "🚀 Calcular aproximación lineal",
    type="primary",
    use_container_width=True,
    key="aprox_lineal_calc",
)

if calcular:
    st.divider()
    try:
        xs, ys = extraer_xy_desde_df(df_actual)
        res = aproximacion_lineal(xs, ys)

        x_eval = parsear_escalar_opcional(x_eval_str)
        y_eval = float(res["f_modelo"](x_eval)) if x_eval is not None else None

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Intercepto a₀", f"{res['a0']:.6f}")
        c2.metric("Pendiente a₁", f"{res['a1']:.6f}")
        c3.metric("Error cuadrático E", f"{res['E']:.6g}")
        c4.metric("Coeficiente R²", f"{res['r2']:.6f}", delta=f"RMSE: {res['rmse']:.4g}", delta_color="off")

        st.subheader("Recta de mínimos cuadrados")
        signo = "+" if res["a1"] >= 0 else "-"
        st.latex(rf"P_1(x) = {res['a0']:.6f} {signo} {abs(res['a1']):.6f}\,x")

        if x_eval is not None and y_eval is not None:
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$P_1({x_eval:g}) = {y_eval:.6f}$**")

        with st.expander("🧮 Ver sistema normal 2 × 2 y determinantes (Cramer)"):
            st.latex(
                rf"\begin{{pmatrix}} {res['m']} & {res['sum_x']:.6g} \\ "
                rf"{res['sum_x']:.6g} & {res['sum_x2']:.6g} \end{{pmatrix}}"
                rf"\begin{{pmatrix}} a_0 \\ a_1 \end{{pmatrix}} = "
                rf"\begin{{pmatrix}} {res['sum_y']:.6g} \\ {res['sum_xy']:.6g} \end{{pmatrix}}"
            )
            st.latex(
                rf"\Delta = {res['det']:.6g}, \qquad "
                rf"a_0 = \frac{{{res['det_a0']:.6g}}}{{{res['det']:.6g}}} = {res['a0']:.6f}, \qquad "
                rf"a_1 = \frac{{{res['det_a1']:.6g}}}{{{res['det']:.6g}}} = {res['a1']:.6f}"
            )

        fig = crear_grafica_ajuste_discreto(
            xs,
            ys,
            res["f_modelo"],
            titulo=expr_aprox_a_html(res["pol_sympy"], lhs="P<sub>1</sub>(x)"),
            nombre_modelo="Recta P₁(x)",
            mostrar_residuos=mostrar_residuos,
            x_eval=x_eval,
            y_eval=y_eval,
        )
        st.plotly_chart(fig, use_container_width=True)

        st.subheader("Tabla de sumatorias y residuos")
        st.dataframe(res["df_tabla"], use_container_width=True, hide_index=True)
    except Exception as exc:
        st.error(f"Error al calcular la aproximación lineal: {exc}")

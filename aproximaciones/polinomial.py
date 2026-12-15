import pandas as pd
import streamlit as st
import sympy as sp

from aproximaciones._ui_puntos import editor_puntos_xy
from aproximaciones.metodos.graficas_aprox import crear_grafica_ajuste_discreto
from aproximaciones.metodos.metodo_polinomial import aproximacion_polinomial
from aproximaciones.metodos.util_aprox import (
    cargar_doc_aprox,
    expr_aprox_a_html,
    extraer_xy_desde_df,
    parsear_escalar_opcional,
)

st.title("📈 Aproximación Polinomial Discreta")
st.markdown(
    "Ajusta un polinomio $P_n(x) = \\sum_{j=0}^n a_j x^j$ de grado $n$ sobre $m$ datos $(x_i, y_i)$ "
    "resolviendo el sistema normal $(n + 1) \\times (n + 1)$."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_aprox("polinomial.md"))

df_actual = editor_puntos_xy(
    "aprox_pol",
    xs_default=[0.0, 0.25, 0.5, 0.75, 1.0],
    ys_default=[1.0, 1.284, 1.6487, 2.117, 2.7183],
    min_puntos=2,
)

c_deg, c_eval, c_res = st.columns([0.28, 0.40, 0.32], vertical_alignment="bottom")
with c_deg:
    grado = int(
        st.number_input(
            "Grado del polinomio (n)",
            min_value=1,
            max_value=10,
            value=2,
            step=1,
            key="aprox_pol_grado",
        )
    )
with c_eval:
    x_eval_str = st.text_input(
        "Evaluar Pₙ(x) en un punto x* (opcional)",
        value="",
        placeholder="Ej: 0.6",
        key="aprox_pol_x_eval",
    )
with c_res:
    mostrar_residuos = st.checkbox(
        "Mostrar residuos verticales",
        value=True,
        key="aprox_pol_residuos",
    )

calcular = st.button(
    "🚀 Calcular polinomio de ajuste",
    type="primary",
    use_container_width=True,
    key="aprox_pol_calc",
)

if calcular:
    st.divider()
    try:
        xs, ys = extraer_xy_desde_df(df_actual)
        res = aproximacion_polinomial(xs, ys, grado=grado)

        x_eval = parsear_escalar_opcional(x_eval_str)
        y_eval = float(res["f_modelo"](x_eval)) if x_eval is not None else None

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Error cuadrático E", f"{res['E']:.6g}")
        c2.metric("RMSE", f"{res['rmse']:.6g}")
        c3.metric("Coeficiente R²", f"{res['r2']:.6f}")
        c4.metric("Condición κ(A)", f"{res['condicion']:.2e}")

        if res["condicion"] > 1e8:
            st.warning(
                f"La matriz normal está mal condicionada ($\\kappa(A) \\approx {res['condicion']:.2e}$). "
                "Grados altos pueden amplificar errores de redondeo."
            )

        st.subheader(f"Polinomio de mínimos cuadrados de grado {grado}")
        st.latex(rf"P_{{{grado}}}(x) = {sp.latex(res['pol_sympy'])}")

        if x_eval is not None and y_eval is not None:
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$P_{{{grado}}}({x_eval:g}) = {y_eval:.6f}$**")

        with st.expander(f"🧮 Ver sistema normal ({grado + 1} × {grado + 1}) y coeficientes"):
            st.dataframe(res["df_sistema"], use_container_width=True)
            df_coef = pd.DataFrame(
                {
                    "Coeficiente": [f"a_{j}" for j in range(grado + 1)],
                    "Término": [f"x^{j}" if j > 1 else ("x" if j == 1 else "1") for j in range(grado + 1)],
                    "Valor": res["coeficientes"],
                }
            )
            st.dataframe(df_coef, use_container_width=True, hide_index=True)

        fig = crear_grafica_ajuste_discreto(
            xs,
            ys,
            res["f_modelo"],
            titulo=expr_aprox_a_html(res["pol_sympy"], lhs=f"P<sub>{grado}</sub>(x)"),
            nombre_modelo=f"Polinomio P_{grado}(x)",
            mostrar_residuos=mostrar_residuos,
            x_eval=x_eval,
            y_eval=y_eval,
        )
        st.plotly_chart(fig, use_container_width=True)

        st.subheader("Tabla de valores ajustados y residuos")
        st.dataframe(res["df_tabla"], use_container_width=True, hide_index=True)
    except Exception as exc:
        st.error(f"Error al calcular la aproximación polinomial: {exc}")

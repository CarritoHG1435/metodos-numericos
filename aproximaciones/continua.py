import pandas as pd
import streamlit as st
import sympy as sp

from aproximaciones.metodos.graficas_aprox import crear_grafica_ajuste_continuo
from aproximaciones.metodos.metodo_continua import aproximacion_continua
from aproximaciones.metodos.util_aprox import (
    cargar_doc_aprox,
    expr_aprox_a_html,
    parsear_escalar_opcional,
    parsear_funcion_x,
)

st.title("📈 Aproximación Polinomial Continua")
st.markdown(
    "Encuentra el polinomio $P_n(x) = \\sum_{i=0}^n a_i x^i$ que minimiza el error cuadrático integrado "
    "$E = \\int_a^b [f(x) - P_n(x)]^2\\,dx$ para una función continua $f \\in C[a, b]$."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_aprox("continua.md"))

with st.form("form_aprox_continua"):
    st.subheader("Parámetros de entrada")
    funcion_str = st.text_input(
        "Función continua f(x)",
        value="sin(pi*x)",
        help="Por defecto carga el ejemplo del apunte: sin(pi*x) en [0, 2] con grado 3. Admite exp(x), ln(x), sen(x), pi, e, ^.",
    )
    c1, c2, c3, c4 = st.columns(4)
    with c1:
        a = st.number_input("Límite inferior (a)", value=0.0, format="%.6g")
    with c2:
        b = st.number_input("Límite superior (b)", value=2.0, format="%.6g")
    with c3:
        grado = int(st.number_input("Grado del polinomio (n)", value=3, min_value=0, max_value=10, step=1))
    with c4:
        x_eval_str = st.text_input(
            "Evaluar en x* (opcional)",
            value="",
            placeholder="Ej: 0.5",
        )

    calcular = st.form_submit_button(
        "🚀 Calcular aproximación continua",
        type="primary",
        use_container_width=True,
    )

if calcular:
    st.divider()
    try:
        f_num, expr_f = parsear_funcion_x(funcion_str)
        res = aproximacion_continua(f_num, a, b, grado=grado)

        x_eval = parsear_escalar_opcional(x_eval_str)

        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Error cuadrático E", f"{res['E']:.6g}")
        m2.metric("Norma L² (√E)", f"{res['error_l2']:.6g}")
        m3.metric("Error máx. |f − Pₙ|", f"{res['error_max']:.6g}")
        m4.metric("Condición κ(A)", f"{res['condicion']:.2e}")

        if res["es_hilbert"]:
            st.info(
                f"En $[0, 1]$ la matriz normal coincide con la **matriz de Hilbert** $H_{{{grado + 1}}}$ "
                "cuyas entradas son $A_{j,i} = \\frac{1}{i + j + 1}$."
            )
        if res["condicion"] > 1e8:
            st.warning(
                f"Número de condición elevado ($\\kappa(A) \\approx {res['condicion']:.2e}$). "
                "La base monomial $\\{1, x, \\dots, x^n\\}$ pierde precisión numérica para grados altos."
            )

        st.subheader(f"Polinomio continuo de grado {grado} en [{a:g}, {b:g}]")
        st.latex(rf"f(x) = {sp.latex(expr_f)} \approx P_{{{grado}}}(x) = {sp.latex(res['pol_sympy'])}")

        if x_eval is not None:
            fx_val = float(f_num(x_eval))
            px_val = float(res["p_modelo"](x_eval))
            err_val = abs(fx_val - px_val)
            st.success(
                f"Evaluación en $x^* = {x_eval:g}$: **$f(x^*) = {fx_val:.6f}$**, "
                f"**$P_{{{grado}}}(x^*) = {px_val:.6f}$**, error absoluto **$|f - P_{{{grado}}}| = {err_val:.2e}$**."
            )

        fig = crear_grafica_ajuste_continuo(
            f_num,
            res["p_modelo"],
            a,
            b,
            titulo=expr_aprox_a_html(res["pol_sympy"], lhs=f"P<sub>{grado}</sub>(x)"),
            grado=grado,
        )
        st.plotly_chart(fig, use_container_width=True)

        with st.expander("🧮 Ver matriz de momentos, vector RHS y coeficientes", expanded=True):
            st.dataframe(res["df_sistema"], use_container_width=True)
            df_coef = pd.DataFrame(
                {
                    "Coeficiente": [f"a_{i}" for i in range(grado + 1)],
                    "Término": [f"x^{i}" if i > 1 else ("x" if i == 1 else "1") for i in range(grado + 1)],
                    "Valor": res["coeficientes"],
                }
            )
            st.dataframe(df_coef, use_container_width=True, hide_index=True)
    except Exception as exc:
        st.error(f"Error al calcular la aproximación continua: {exc}")

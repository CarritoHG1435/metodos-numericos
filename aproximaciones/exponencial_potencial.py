import numpy as np
import streamlit as st

from aproximaciones._ui_puntos import editor_puntos_xy
from aproximaciones.metodos.graficas_aprox import crear_grafica_ajuste_discreto
from aproximaciones.metodos.metodo_exponencial_potencial import (
    aproximacion_exponencial,
    aproximacion_potencial,
)
from aproximaciones.metodos.util_aprox import (
    cargar_doc_aprox,
    extraer_xy_desde_df,
    parsear_escalar_opcional,
)

st.title("📈 Aproximación Exponencial y Potencial")
st.markdown(
    "Linealiza modelos no lineales mediante logaritmo natural para resolverlos por mínimos cuadrados lineales: "
    "$y = b\\,e^{ax}$ ($\\ln y = \\ln b + ax$) y $y = b\\,x^a$ ($\\ln y = \\ln b + a\\ln x$)."
)

with st.expander("📖 Ver fórmula y teoría"):
    st.markdown(cargar_doc_aprox("exponencial_potencial.md"))

modelo_sel = st.radio(
    "Modelo no lineal a ajustar:",
    ["Exponencial: y = b·e^(a·x)", "Potencial: y = b·x^a"],
    horizontal=True,
    key="aprox_exp_pot_modo",
)
es_exponencial = modelo_sel.startswith("Exponencial")

if es_exponencial:
    df_actual = editor_puntos_xy(
        "aprox_exp",
        xs_default=[1.0, 2.0, 3.0, 4.0],
        ys_default=[2.5, 4.1, 6.7, 11.1],
        min_puntos=2,
    )
    st.caption("Restricción de dominio: todos los valores $y_i$ deben ser estrictamente positivos ($y_i > 0$).")
else:
    df_actual = editor_puntos_xy(
        "aprox_pot",
        xs_default=[1.0, 2.0, 3.0, 4.0],
        ys_default=[2.1, 7.9, 18.2, 31.8],
        min_puntos=2,
    )
    st.caption("Restricción de dominio: todos los valores $x_i$ e $y_i$ deben ser estrictamente positivos ($x_i > 0,\\, y_i > 0$).")

col_eval, col_opt = st.columns([0.6, 0.4], vertical_alignment="bottom")
with col_eval:
    x_eval_str = st.text_input(
        "Evaluar el modelo en un punto x* (opcional)",
        value="",
        placeholder="Ej: 2.5",
        key="aprox_exp_pot_x_eval",
    )
with col_opt:
    mostrar_residuos = st.checkbox(
        "Mostrar residuos verticales",
        value=True,
        key="aprox_exp_pot_residuos",
    )

calcular = st.button(
    "🚀 Calcular ajuste por linealización",
    type="primary",
    use_container_width=True,
    key="aprox_exp_pot_calc",
)

if calcular:
    st.divider()
    try:
        xs, ys = extraer_xy_desde_df(df_actual)
        res = aproximacion_exponencial(xs, ys) if es_exponencial else aproximacion_potencial(xs, ys)

        x_eval = parsear_escalar_opcional(x_eval_str)
        if x_eval is not None and not es_exponencial and x_eval <= 0.0:
            raise ValueError("En el modelo potencial y = b·x^a el punto x* debe ser positivo (x* > 0).")
        y_eval = float(res["f_modelo"](x_eval)) if x_eval is not None else None

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Parámetro b = eᶜ", f"{res['b']:.6f}", delta=f"c = ln(b) = {res['c']:.6f}", delta_color="off")
        c2.metric("Exponente a", f"{res['a']:.6f}")
        c3.metric("Error cuadrático E", f"{res['E']:.6g}", delta=f"E lin: {res['E_lineal']:.4g}", delta_color="off")
        c4.metric("R² (espacio original)", f"{res['r2']:.6f}", delta=f"R² lin: {res['r2_lineal']:.6f}", delta_color="off")

        st.subheader("Modelo linealizado y modelo recuperado")
        signo_a = "+" if res["a"] >= 0 else "-"
        if es_exponencial:
            st.latex(
                rf"\text{{Linealizado:}}\quad z = \ln y = {res['c']:.6f} {signo_a} {abs(res['a']):.6f}\,x"
                rf"\qquad \Longrightarrow \qquad "
                rf"\hat{{y}}(x) = {res['b']:.6f}\,e^{{{res['a']:.6f}\,x}}"
            )
            titulo_orig = f"<i>y = {res['b']:.6g}·e<sup>{res['a']:.6g}·x</sup></i>"
            titulo_lin = f"<i>Espacio linealizado: ln(y) = {res['c']:.6g} {signo_a} {abs(res['a']):.6g}·x</i>"
            xlabel_lin = "x"
            x_eval_lin = x_eval
        else:
            st.latex(
                rf"\text{{Linealizado:}}\quad z = \ln y = {res['c']:.6f} {signo_a} {abs(res['a']):.6f}\,\ln x"
                rf"\qquad \Longrightarrow \qquad "
                rf"\hat{{y}}(x) = {res['b']:.6f}\,x^{{{res['a']:.6f}}}"
            )
            titulo_orig = f"<i>y = {res['b']:.6g}·x<sup>{res['a']:.6g}</sup></i>"
            titulo_lin = f"<i>Espacio linealizado: ln(y) = {res['c']:.6g} {signo_a} {abs(res['a']):.6g}·ln(x)</i>"
            xlabel_lin = "u = ln(x)"
            x_eval_lin = float(np.log(x_eval)) if x_eval is not None else None

        y_eval_lin = float(res["f_lineal"](x_eval_lin)) if x_eval_lin is not None else None

        if x_eval is not None and y_eval is not None:
            st.success(f"Evaluación en $x^* = {x_eval:g}$: **$\\hat{{y}}({x_eval:g}) = {y_eval:.6f}$**")

        with st.expander("🧮 Ver sistema normal 2 × 2 en el espacio linealizado"):
            rl = res["res_lineal"]
            st.latex(
                rf"\begin{{pmatrix}} {rl['m']} & {rl['sum_x']:.6g} \\ "
                rf"{rl['sum_x']:.6g} & {rl['sum_x2']:.6g} \end{{pmatrix}}"
                rf"\begin{{pmatrix}} c \\ a \end{{pmatrix}} = "
                rf"\begin{{pmatrix}} {rl['sum_y']:.6g} \\ {rl['sum_xy']:.6g} \end{{pmatrix}}"
            )
            st.latex(
                rf"c = {res['c']:.6f} \implies b = e^{{c}} = {res['b']:.6f}, \qquad a = {res['a']:.6f}"
            )

        fig_orig = crear_grafica_ajuste_discreto(
            xs,
            ys,
            res["f_modelo"],
            titulo=titulo_orig,
            nombre_modelo="Curva ajustada ŷ(x)",
            mostrar_residuos=mostrar_residuos,
            x_eval=x_eval,
            y_eval=y_eval,
            x_min_clip=None if es_exponencial else 1e-4,
        )
        fig_lin = crear_grafica_ajuste_discreto(
            res["x_lin"],
            res["z_lin"],
            res["f_lineal"],
            titulo=titulo_lin,
            nombre_modelo="Recta linealizada",
            mostrar_residuos=mostrar_residuos,
            x_eval=x_eval_lin,
            y_eval=y_eval_lin,
            xlabel=xlabel_lin,
            ylabel="z = ln(y)",
        )

        col_g1, col_g2 = st.columns(2)
        with col_g1:
            st.plotly_chart(fig_orig, use_container_width=True)
        with col_g2:
            st.plotly_chart(fig_lin, use_container_width=True)

        st.subheader("Tabla de transformación, ajuste y residuos")
        st.dataframe(res["df_tabla"], use_container_width=True, hide_index=True)
    except Exception as exc:
        st.error(f"Error al calcular la aproximación: {exc}")

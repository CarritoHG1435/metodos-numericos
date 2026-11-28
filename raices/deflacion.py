import numpy as np
import streamlit as st
import sympy as sp
import plotly.graph_objects as go

from raices.metodos.metodo_deflacion import deflacion_con_pasos, extraer_coeficientes
from raices.metodos.metodo_muller import _normalizar_numero
from util.submit_funcs import a_lambda, iniciar_plot, configurar_animacion


def _formatear_raiz(val):
    val_norm = _normalizar_numero(val)
    if isinstance(val_norm, complex):
        signo = "+" if val_norm.imag >= 0 else "-"
        return f"{val_norm.real:.6f} {signo} {abs(val_norm.imag):.6f}j"
    return f"{float(val_norm):.6f}"


def _preparar_tabla_raices(df):
    df_display = df.copy()
    if "Raíz (r)" in df_display.columns:
        df_display["Raíz (r)"] = df_display["Raíz (r)"].apply(_formatear_raiz)
    if "|P_orig(r)|" in df_display.columns:
        df_display["|P_orig(r)|"] = df_display["|P_orig(r)|"].apply(lambda v: f"{float(v):.2e}")
    return df_display


st.title("📉 Método de Deflación (con Müller)")
st.markdown(
    "Obtiene **todas las raíces** (reales y complejas) de un polinomio $P(x)$ aplicando el **método de Müller** y reduciendo el grado mediante **división sintética (Horner)** hasta llegar a grado $2$, donde se aplica la fórmula general."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./raices/docs/deflacion.md", "r", encoding="utf-8") as file:
        teoria = file.read()
    st.markdown(teoria)

tol_default = st.session_state.get("tol_global", 1e-6)
iter_default = st.session_state.get("max_iter_global", 100)

valido = False
error_msg = None
df_display = None
raices = []
pasos = []
fig = None
fig_complejo = None
expr = None

with st.form("form_deflacion"):
    st.subheader("Parámetros de entrada")

    funcion_str = st.text_input(
        "Polinomio P(x)",
        value="x**4 - 5*x**3 + 11*x**2 - 13*x + 6",
        help="Ingresa un polinomio en x, ej: x**4 - 5*x**3 + 11*x**2 - 13*x + 6",
    )

    col1, col2, col3 = st.columns(3)
    with col1:
        p0 = st.number_input("Punto inicial Müller $p_0$", value=0.0)
    with col2:
        p1 = st.number_input("Punto inicial Müller $p_1$", value=1.0)
    with col3:
        p2 = st.number_input("Punto inicial Müller $p_2$", value=2.0)

    col4, col5 = st.columns(2)
    with col4:
        tolerancia = st.number_input("Tolerancia", value=tol_default, min_value=1e-15, format="%.1e")
    with col5:
        max_iter = st.number_input("Máx. iteraciones (por raíz)", value=iter_default, min_value=1, step=10)

    calcular = st.form_submit_button("🚀 Calcular Todas las Raíces", use_container_width=True)

    if calcular:
        try:
            coefs_orig, expr = extraer_coeficientes(funcion_str)
            f, _ = a_lambda(expr)

            df_raices, raices, pasos = deflacion_con_pasos(
                coefs_orig,
                p0=p0,
                p1=p1,
                p2=p2,
                err=tolerancia,
                max_iter=int(max_iter),
            )
            df_display = _preparar_tabla_raices(df_raices)
            valido = True

            st.markdown(f"Polinomio: $P(x) = {sp.latex(expr)}$")
            raices_texto = ", ".join(_formatear_raiz(r) for r in raices)
            st.text(f"Raíces encontradas ({len(raices)}): {raices_texto}")

            fig, _ = iniciar_plot(f, expr)
            x_curva = np.linspace(-20.0, 20.0, 500)

            # Reconstruir cada polinomio deflacionado paso a paso para animar la deflación
            trazas_por_paso = []
            aux_coefs = list(coefs_orig)
            from raices.metodos.metodo_deflacion import evaluar_polinomio, horner_div_sintetica

            for paso in pasos:
                y_aux = np.array([np.real(evaluar_polinomio(aux_coefs, float(xv))) for xv in x_curva])
                xs_r = [float(np.real(r)) for r in paso["raices_paso"]]
                ys_r = [0.0] * len(xs_r)

                trazas_por_paso.append([
                    go.Scatter(
                        x=x_curva,
                        y=y_aux,
                        mode="lines",
                        name=f"P_paso_{paso['paso']} (grado {paso['grado']})",
                        line=dict(color="#00C0F2", dash="dash", simplify=False),
                    ),
                    go.Scatter(
                        x=xs_r,
                        y=ys_r,
                        mode="markers",
                        name="Raíz(ces) del paso",
                        marker=dict(color="#00F2A9", size=10, symbol="diamond"),
                    ),
                ])

                if paso["cociente_latex"] is not None:
                    aux_coefs, _ = horner_div_sintetica(aux_coefs, paso["raices_paso"][0])

            configurar_animacion(fig, trazas_por_paso)

            # Marcadores fijos de todas las raíces reales encontradas sobre el polinomio original
            raices_reales = [float(r) for r in raices if not isinstance(r, complex)]
            if raices_reales:
                fig.add_scatter(
                    x=raices_reales,
                    y=[0.0] * len(raices_reales),
                    mode="markers",
                    name="Todas las raíces reales",
                    marker=dict(color="#FFA500", size=9, symbol="circle-open", line=dict(width=2)),
                )

            # Plano complejo (Argand) si hay raíces complejas
            if any(isinstance(r, complex) for r in raices):
                fig_complejo = go.Figure()
                fig_complejo.add_trace(go.Scatter(
                    x=[float(np.real(r)) for r in raices],
                    y=[float(np.imag(r)) for r in raices],
                    mode="markers+text",
                    text=[f"r{i + 1}" for i in range(len(raices))],
                    textposition="top center",
                    name="Raíces en ℂ",
                    marker=dict(color="#00F2A9", size=10),
                ))
                fig_complejo.update_layout(
                    title=dict(text="Raíces en el plano complejo (Re vs Im)", font=dict(color="white", size=16), x=0.5),
                    paper_bgcolor="#0e1117",
                    plot_bgcolor="#262730",
                    font=dict(color="white"),
                    xaxis=dict(title="Parte Real", zeroline=True, zerolinecolor="white"),
                    yaxis=dict(title="Parte Imaginaria", zeroline=True, zerolinecolor="white"),
                    height=350,
                )
        except Exception as exc:
            error_msg = str(exc)

if calcular:
    st.divider()
    if valido:
        col_tabla, col_grafica = st.columns([0.85, 1.15], vertical_alignment="center")
        with col_grafica:
            st.plotly_chart(fig, use_container_width=True)
            if fig_complejo is not None:
                st.plotly_chart(fig_complejo, use_container_width=True)
        with col_tabla:
            st.subheader("Resumen de raíces")
            st.dataframe(df_display, use_container_width=True)

        st.subheader("Detalle por paso de deflación")
        for paso in pasos:
            with st.expander(f"Paso {paso['paso']} — Grado {paso['grado']} ({paso['metodo']})"):
                st.markdown(f"**Polinomio actual:** ${paso['polinomio_latex']}$")
                raices_p = ", ".join(f"`{_formatear_raiz(r)}`" for r in paso["raices_paso"])
                st.markdown(f"**Raíz(ces) obtenida(s):** {raices_p}")
                if paso["cociente_latex"] is not None:
                    st.markdown(
                        f"**Cociente deflacionado $Q(x)$:** ${paso['cociente_latex']}$ "
                        f"(residuo $\\vert b_0 \\vert = {paso['residuo']:.2e}$)"
                    )
                if paso["df_muller"] is not None:
                    df_m = paso["df_muller"].copy()
                    for col in df_m.columns:
                        if df_m[col].apply(lambda v: isinstance(v, (complex, np.complexfloating))).any():
                            df_m[col] = df_m[col].apply(_formatear_raiz)
                    st.dataframe(df_m, use_container_width=True)
    else:
        st.error(f"Error al calcular las raíces: {error_msg}")

import plotly.graph_objects as go
import streamlit as st
import sympy as sp

from di_numerica.integracion.metodos.metodo_integracion_multiple import (
    parsear_multivar,
    simpson_doble,
    simpson_triple,
)

st.title("🧱 Integración Múltiple (Simpson 1/3 en 2D y 3D)")
st.markdown(
    "Aproxima integrales dobles $\\int_a^b\\int_{c(x)}^{d(x)} f(x,y)\\,dy\\,dx$ y triples "
    "$\\int_a^b\\int_{c(x)}^{d(x)}\\int_{\\alpha(x,y)}^{\\beta(x,y)} f(x,y,z)\\,dz\\,dy\\,dx$ "
    "mediante la **Regla de Simpson 1/3 compuesta** (admite límites constantes y variables)."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./di_numerica/integracion/docs/integracion_multiple.md", "r", encoding="utf-8") as file:
        st.markdown(file.read())

dim = st.radio(
    "Dimensión de la integral:",
    ["Integral Doble — 2 variables (x, y)", "Integral Triple — 3 variables (x, y, z)"],
    horizontal=True,
    key="int_mult_dim",
)

if dim.startswith("Integral Doble"):
    with st.form("form_simpson_2d"):
        st.subheader("Parámetros de la integral doble")
        f_str = st.text_input(
            "Integrando f(x, y)",
            value="x**2 + y**2",
            help="Usa variables x, y. Admite sin/sen, cos, exp, ln, pi, e, ^.",
        )
        c1, c2, c3, c4 = st.columns(4)
        with c1:
            a = st.number_input("a (límite inf. x)", value=0.0, format="%.6g")
        with c2:
            b = st.number_input("b (límite sup. x)", value=1.0, format="%.6g")
        with c3:
            c_str = st.text_input("c(x) (límite inf. y)", value="0", help="Constante o expresión en x, ej: 0, x**2")
        with c4:
            d_str = st.text_input("d(x) (límite sup. y)", value="x", help="Constante o expresión en x, ej: 1, x")

        cn, cm = st.columns(2)
        with cn:
            n = int(st.number_input("Subintervalos en x (n par)", min_value=2, max_value=100, value=4, step=2))
        with cm:
            m = int(st.number_input("Subintervalos en y (m par)", min_value=2, max_value=100, value=4, step=2))

        calcular = st.form_submit_button("🚀 Calcular Integral Doble", type="primary", width="stretch")

    if calcular:
        st.divider()
        try:
            f_xy, expr_f = parsear_multivar(f_str, ("x", "y"))
            c_fn, expr_c = parsear_multivar(c_str, ("x",))
            d_fn, expr_d = parsear_multivar(d_str, ("x",))

            res = simpson_doble(f_xy, a, b, c_fn, d_fn, n=n, m=m)

            m1, m2, m3, m4 = st.columns(4)
            m1.metric("Integral aproximada I", f"{res['integral']:.8f}")
            m2.metric("Paso exterior hₓ", f"{res['h_x']:.6g}")
            m3.metric("Subintervalos (n × m)", f"{res['n']} × {res['m']}")
            m4.metric("Evaluaciones de f(x, y)", f"{res['evaluaciones']}")

            st.latex(
                rf"\int_{{{a:g}}}^{{{b:g}}} \int_{{{sp.latex(expr_c)}}}^{{{sp.latex(expr_d)}}} "
                rf"\left({sp.latex(expr_f)}\right)\,dy\,dx \approx {res['integral']:.10f}"
            )

            # Superficie 3D sobre el dominio exacto (constante o variable)
            fig = go.Figure()
            fig.add_trace(
                go.Surface(
                    x=res["X_grid"],
                    y=res["Y_grid"],
                    z=res["Z_grid"],
                    colorscale="Viridis",
                    opacity=0.88,
                    name="f(x, y)",
                )
            )
            if res["evaluaciones"] <= 441:
                fig.add_trace(
                    go.Scatter3d(
                        x=res["X_grid"].ravel(),
                        y=res["Y_grid"].ravel(),
                        z=res["Z_grid"].ravel(),
                        mode="markers",
                        name="Nodos de Simpson",
                        marker=dict(size=3.5, color="#FF4B4B"),
                    )
                )
            fig.update_layout(
                title=dict(text="Superficie z = f(x, y) sobre el dominio de integración", font=dict(color="white", size=16), x=0.5),
                paper_bgcolor="#0e1117",
                font=dict(color="white"),
                scene=dict(
                    bgcolor="#262730",
                    xaxis=dict(title="x", gridcolor="rgba(255,255,255,0.15)"),
                    yaxis=dict(title="y", gridcolor="rgba(255,255,255,0.15)"),
                    zaxis=dict(title="f(x, y)", gridcolor="rgba(255,255,255,0.15)"),
                ),
                height=520,
                margin=dict(l=20, r=20, t=50, b=20),
            )
            st.plotly_chart(fig, width="stretch")

            st.subheader("Tabla de integrales internas J(xᵢ) por nodo exterior")
            st.dataframe(res["df_rebanadas"], width="stretch", hide_index=True)
        except Exception as exc:
            st.error(f"Error al calcular la integral doble: {exc}")

else:
    with st.form("form_simpson_3d"):
        st.subheader("Parámetros de la integral triple")
        f_str = st.text_input(
            "Integrando f(x, y, z)",
            value="x*y + z**2",
            help="Usa variables x, y, z. Admite sin/sen, cos, exp, ln, pi, e, ^.",
        )
        c1, c2, c3, c4 = st.columns(4)
        with c1:
            a = st.number_input("a (límite inf. x)", value=0.0, format="%.6g")
        with c2:
            b = st.number_input("b (límite sup. x)", value=1.0, format="%.6g")
        with c3:
            c_str = st.text_input("c(x) (límite inf. y)", value="0")
        with c4:
            d_str = st.text_input("d(x) (límite sup. y)", value="2")

        ca, cb = st.columns(2)
        with ca:
            alpha_str = st.text_input("α(x, y) (límite inf. z)", value="0", help="Constante o función de x, y")
        with cb:
            beta_str = st.text_input("β(x, y) (límite sup. z)", value="1", help="Constante o función de x, y")

        cn, cm, cl = st.columns(3)
        with cn:
            n = int(st.number_input("Subintervalos en x (n par)", min_value=2, max_value=24, value=4, step=2))
        with cm:
            m = int(st.number_input("Subintervalos en y (m par)", min_value=2, max_value=24, value=4, step=2))
        with cl:
            l = int(st.number_input("Subintervalos en z (ℓ par)", min_value=2, max_value=24, value=4, step=2))

        calcular = st.form_submit_button("🚀 Calcular Integral Triple", type="primary", width="stretch")

    if calcular:
        st.divider()
        try:
            f_xyz, expr_f = parsear_multivar(f_str, ("x", "y", "z"))
            c_fn, expr_c = parsear_multivar(c_str, ("x",))
            d_fn, expr_d = parsear_multivar(d_str, ("x",))
            alpha_fn, expr_al = parsear_multivar(alpha_str, ("x", "y"))
            beta_fn, expr_be = parsear_multivar(beta_str, ("x", "y"))

            res = simpson_triple(f_xyz, a, b, c_fn, d_fn, alpha_fn, beta_fn, n=n, m=m, l=l)

            m1, m2, m3, m4 = st.columns(4)
            m1.metric("Integral aproximada I", f"{res['integral']:.8f}")
            m2.metric("Paso exterior hₓ", f"{res['h_x']:.6g}")
            m3.metric("Malla (n × m × ℓ)", f"{res['n']} × {res['m']} × {res['l']}")
            m4.metric("Evaluaciones de f(x,y,z)", f"{res['evaluaciones']}")

            st.latex(
                rf"\int_{{{a:g}}}^{{{b:g}}} \int_{{{sp.latex(expr_c)}}}^{{{sp.latex(expr_d)}}} "
                rf"\int_{{{sp.latex(expr_al)}}}^{{{sp.latex(expr_be)}}} "
                rf"\left({sp.latex(expr_f)}\right)\,dz\,dy\,dx \approx {res['integral']:.10f}"
            )

            df_reb = res["df_rebanadas"]
            fig = go.Figure()
            fig.add_trace(
                go.Scatter(
                    x=df_reb["xᵢ"],
                    y=df_reb["G(xᵢ) = ∬ f(xᵢ, y, z) dz dy"],
                    mode="lines+markers",
                    fill="tozeroy",
                    fillcolor="rgba(0, 192, 242, 0.2)",
                    line=dict(color="#00C0F2", width=2.5),
                    marker=dict(color="#FF4B4B", size=9),
                    name="G(xᵢ) = ∬ f(xᵢ, y, z) dz dy",
                )
            )
            fig.update_layout(
                title=dict(text="Perfil de integrales de sección transversal G(xᵢ) en [a, b]", font=dict(color="white", size=16), x=0.5),
                paper_bgcolor="#0e1117",
                plot_bgcolor="#262730",
                font=dict(color="white"),
                xaxis=dict(title="x", gridcolor="rgba(255,255,255,0.1)", showline=True, linecolor="white", mirror=True),
                yaxis=dict(title="G(x)", gridcolor="rgba(255,255,255,0.1)", showline=True, linecolor="white", mirror=True),
                margin=dict(l=45, r=35, t=55, b=45),
            )
            st.plotly_chart(fig, width="stretch")

            st.subheader("Tabla de integrales de sección G(xᵢ) por nodo exterior")
            st.dataframe(df_reb, width="stretch", hide_index=True)
        except Exception as exc:
            st.error(f"Error al calcular la integral triple: {exc}")

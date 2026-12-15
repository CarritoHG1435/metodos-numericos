import pandas as pd
import streamlit as st

from punto_flotante.metodos.metodo_punto_flotante import (
    aritmetica_k_digitos,
    calcular_errores,
    decimal_a_ieee754,
    ieee754_a_decimal,
)

st.title("💻 Punto Flotante (IEEE 754) y Errores Numéricos")
st.markdown(
    "Explora la representación binaria **IEEE 754** en 32 y 64 bits, decodifica cadenas de bits "
    "y analiza **errores absolutos, relativos, cifras significativas y aritmética de $k$ dígitos**."
)

with st.expander("📖 Ver fórmula y teoría"):
    with open("./punto_flotante/docs/punto_flotante.md", "r", encoding="utf-8") as file:
        st.markdown(file.read())


def _mostrar_desglose_ieee(info: dict):
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Tipo IEEE 754", info["tipo"])
    c2.metric("Valor almacenado", f"{info['valor_float']:.12g}")
    c3.metric("Exponente real", "—" if info["exp_real"] is None else f"{info['exp_real']} (c={info['exp_almacenado']})")
    c4.metric("Épsilon de máquina", f"{info['epsilon_maquina']:.3e}")

    st.latex(info["formula_latex"])

    # Tarjeta visual coloreada por campo (Signo / Exponente / Mantisa)
    st.markdown(
        f"""
        <div style="font-family: monospace; font-size: 15px; line-height: 1.9;
                    background:#161b22; padding:12px 16px; border-radius:8px; border:1px solid #30363d; overflow-x:auto;">
            <span style="background:#8b1d2c; color:white; padding:3px 7px; border-radius:4px;" title="Signo">{info['signo_bit']}</span>
            <span style="background:#1f6feb; color:white; padding:3px 7px; border-radius:4px; margin-left:4px;" title="Exponente">{info['exp_bits']}</span>
            <span style="background:#1b7f5c; color:white; padding:3px 7px; border-radius:4px; margin-left:4px;" title="Mantisa">{info['mant_bits']}</span>
        </div>
        <div style="font-size: 13px; color: #c9d1d9; margin-top: 6px;">
            🟥 Signo (1 bit) &nbsp;·&nbsp; 🟦 Exponente ({len(info['exp_bits'])} bits, bias = {info['bias']}) &nbsp;·&nbsp; 🟩 Mantisa ({len(info['mant_bits'])} bits) &nbsp;·&nbsp; Hex: <code>{info['hex_repr']}</code>
        </div>
        """,
        unsafe_allow_html=True,
    )

    if info["valor_exacto_dec"] is not None:
        st.caption(f"Valor decimal exacto representado en memoria: `{info['valor_exacto_dec']}`")
    if info.get("error_representacion") is not None:
        err_r = info["error_representacion"]
        if err_r == 0:
            st.success("Representación binaria **exacta** (error de representación = 0).")
        else:
            st.warning(f"Error exacto de representación en binario: `{err_r:.4e}`")


tab_dec, tab_bits, tab_err = st.tabs(
    [
        "🔢 Decimal → IEEE 754",
        "🧬 Bits IEEE 754 → Decimal",
        "📏 Errores y Aritmética de k Dígitos",
    ]
)

with tab_dec:
    with st.form("form_dec_ieee"):
        c_val, c_prec = st.columns([0.65, 0.35])
        with c_val:
            val_str = st.text_input(
                "Número decimal",
                value="0.1",
                help="Ejemplos: 0.1, -6.5, 3.141592653589793, 1e-38, inf, nan",
            )
        with c_prec:
            prec = st.radio("Precisión", [64, 32], format_func=lambda b: f"{b} bits ({'double' if b == 64 else 'float'})", horizontal=True)
        btn_dec = st.form_submit_button("🚀 Convertir a IEEE 754", type="primary", width="stretch")

    if btn_dec:
        try:
            info = decimal_a_ieee754(val_str, precision=prec)
            _mostrar_desglose_ieee(info)
        except Exception as exc:
            st.error(f"Error al convertir a IEEE 754: {exc}")

with tab_bits:
    with st.form("form_bits_ieee"):
        bits_in = st.text_input(
            "Cadena binaria de 32 o 64 bits (se permiten espacios)",
            value="1 10000001 10100000000000000000000",
            help="Ejemplo por defecto (32 bits): -6.5 = 1 10000001 10100000000000000000000",
        )
        btn_bits = st.form_submit_button("🚀 Decodificar bits IEEE 754", type="primary", width="stretch")

    if btn_bits:
        try:
            info_b = ieee754_a_decimal(bits_in)
            _mostrar_desglose_ieee(info_b)
        except Exception as exc:
            st.error(f"Error al decodificar los bits: {exc}")

with tab_err:
    with st.form("form_errores_k"):
        st.subheader("1. Comparación entre valor exacto p y aproximación p*")
        ce1, ce2 = st.columns(2)
        with ce1:
            p_exacto = st.number_input("Valor exacto (p)", value=3.141592653589793, format="%.15g")
        with ce2:
            p_aprox = st.number_input("Aproximación (p*)", value=3.1416, format="%.15g")

        st.subheader("2. Aritmética decimal de k dígitos (corte vs. redondeo)")
        ck1, ck2 = st.columns([0.65, 0.35])
        with ck1:
            val_k_str = st.text_input("Número decimal a recortar / redondear", value="3.141592653589793")
        with ck2:
            k_dig = int(st.number_input("Dígitos significativos (k)", min_value=1, max_value=15, value=4, step=1))

        btn_err = st.form_submit_button("🚀 Calcular errores y aritmética de k dígitos", type="primary", width="stretch")

    if btn_err:
        try:
            er = calcular_errores(p_exacto, p_aprox)
            m1, m2, m3, m4 = st.columns(4)
            m1.metric("Error absoluto |p − p*|", f"{er['error_abs']:.6e}")
            m2.metric("Error relativo", "Indefinido (p = 0)" if er["error_rel"] is None else f"{er['error_rel']:.6e}")
            m3.metric("Error porcentual", "—" if er["error_pct"] is None else f"{er['error_pct']:.6g} %")
            m4.metric("Cifras significativas (t)", "—" if er["cifras_significativas"] is None else f"{er['cifras_significativas']}")

            ak = aritmetica_k_digitos(val_k_str, k=k_dig)
            df_k = pd.DataFrame(
                [
                    {
                        "Técnica": f"Corte (truncamiento) a {k_dig} dígitos",
                        "Resultado": str(ak["corte"]["valor"]),
                        "Notación científica": ak["corte"]["texto"],
                        "Error absoluto": f"{ak['corte']['error_abs']:.4e}",
                        "Error relativo": f"{ak['corte']['error_rel']:.4e}",
                    },
                    {
                        "Técnica": f"Redondeo a {k_dig} dígitos",
                        "Resultado": str(ak["redondeo"]["valor"]),
                        "Notación científica": ak["redondeo"]["texto"],
                        "Error absoluto": f"{ak['redondeo']['error_abs']:.4e}",
                        "Error relativo": f"{ak['redondeo']['error_rel']:.4e}",
                    },
                ]
            )
            st.subheader(f"Comparación de corte y redondeo para `{val_k_str}` (k = {k_dig})")
            st.dataframe(df_k, width="stretch", hide_index=True)
        except Exception as exc:
            st.error(f"Error al calcular: {exc}")

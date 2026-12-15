"""Componente reutilizable de edición de tabla de puntos (x_i, y_i) para Aproximaciones."""

import pandas as pd
import streamlit as st


def editor_puntos_xy(clave_prefijo: str, xs_default: list, ys_default: list, min_puntos: int = 2):
    """
    Muestra un st.data_editor dinámico con botones para agregar/quitar puntos y devuelve
    el DataFrame actual limpio de filas completamente vacías.
    """
    df_key = f"{clave_prefijo}_df"
    ver_key = f"{clave_prefijo}_ver"

    if df_key not in st.session_state:
        st.session_state[df_key] = pd.DataFrame(
            {"x": [float(v) for v in xs_default], "y": [float(v) for v in ys_default]}
        )
    if ver_key not in st.session_state:
        st.session_state[ver_key] = 0

    st.subheader("Conjunto de datos $(x_i, y_i)$")
    st.caption(
        "Edita las celdas directamente o usa los botones para agregar/quitar puntos."
    )

    tabla_editada = st.data_editor(
        st.session_state[df_key],
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "x": st.column_config.NumberColumn("xᵢ", format="%.6g", required=False),
            "y": st.column_config.NumberColumn("yᵢ", format="%.6g", required=False),
        },
        key=f"editor_{clave_prefijo}_{st.session_state[ver_key]}",
    )

    df_actual = tabla_editada.dropna(how="all").reset_index(drop=True)
    c_add, c_del, c_cnt = st.columns([0.3, 0.3, 0.4], vertical_alignment="center")
    with c_add:
        if st.button("➕ Agregar punto", key=f"{clave_prefijo}_add", use_container_width=True):
            nuevo_x = float(df_actual["x"].dropna().iloc[-1]) + 1.0 if not df_actual["x"].dropna().empty else 1.0
            st.session_state[df_key] = pd.concat(
                [df_actual, pd.DataFrame({"x": [nuevo_x], "y": [1.0]})],
                ignore_index=True,
            )
            st.session_state[ver_key] += 1
            st.rerun()
    with c_del:
        if st.button(
            "➖ Quitar último punto",
            key=f"{clave_prefijo}_del",
            disabled=(len(df_actual) <= min_puntos),
            use_container_width=True,
        ):
            st.session_state[df_key] = df_actual.iloc[:-1].copy()
            st.session_state[ver_key] += 1
            st.rerun()
    with c_cnt:
        st.caption(f"Puntos actuales: **m = {len(df_actual)}**")

    return df_actual

from edos._ui_edo import renderizar_edo_paso_fijo
from edos.metodos.metodo_rk3 import resolver_rk3

renderizar_edo_paso_fijo(
    titulo="📐 EDOs — Método de Runge-Kutta 3 (RK3)",
    descripcion=(
        "Aproxima el Problema de Valor Inicial $y' = f(t, y)$, $y(a) = \\alpha_0$ con el esquema "
        "clásico de Kutta de tres etapas y orden $O(h^3)$."
    ),
    doc_archivo="rk3.md",
    form_key="form_rk3",
    nombre_corto="RK3",
    orden_texto="O(h^3)",
    solver_fn=resolver_rk3,
    columnas_etapas=[("k_1", "k₁"), ("k_2", "k₂"), ("k_3", "k₃")],
    formula_latex_fn=lambda r: (
        rf"w_{{i+1}} = w_i + \frac{{h}}{{6}}\bigl(k_1 + 4k_2 + k_3\bigr), \quad "
        rf"k_1 = f(t_i, w_i),\; k_2 = f\!\left(t_i+\tfrac{{h}}{{2}},\, w_i+\tfrac{{h}}{{2}}k_1\right),\; "
        rf"k_3 = f(t_i+h,\, w_i - h k_1 + 2h k_2) \quad \bigl(h = {r['h']:.6g}\bigr)"
    ),
)

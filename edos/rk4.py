from edos._ui_edo import renderizar_edo_paso_fijo
from edos.metodos.metodo_rk4 import resolver_rk4

renderizar_edo_paso_fijo(
    titulo="📐 EDOs — Método de Runge-Kutta 4 (RK4 Clásico)",
    descripcion=(
        "Aproxima el Problema de Valor Inicial $y' = f(t, y)$, $y(a) = \\alpha_0$ combinando "
        "cuatro etapas ponderadas por paso para alcanzar orden $O(h^4)$."
    ),
    doc_archivo="rk4.md",
    form_key="form_rk4",
    nombre_corto="RK4",
    orden_texto="O(h^4)",
    solver_fn=resolver_rk4,
    columnas_etapas=[("k_1", "k₁"), ("k_2", "k₂"), ("k_3", "k₃"), ("k_4", "k₄")],
    formula_latex_fn=lambda r: (
        rf"w_{{i+1}} = w_i + \frac{{1}}{{6}}\bigl(k_1 + 2k_2 + 2k_3 + k_4\bigr), \quad "
        rf"k_1 = h f(t_i, w_i),\; k_2 = h f\!\left(t_i+\tfrac{{h}}{{2}},\, w_i+\tfrac{{1}}{{2}}k_1\right),\; "
        rf"k_3 = h f\!\left(t_i+\tfrac{{h}}{{2}},\, w_i+\tfrac{{1}}{{2}}k_2\right),\; "
        rf"k_4 = h f(t_i+h,\, w_i+k_3) \quad \bigl(h = {r['h']:.6g}\bigr)"
    ),
)

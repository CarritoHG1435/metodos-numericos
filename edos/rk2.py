from edos._ui_edo import renderizar_edo_paso_fijo
from edos.metodos.metodo_rk2 import resolver_rk2

renderizar_edo_paso_fijo(
    titulo="📐 EDOs — Método de Runge-Kutta 2 (RK2 — Punto Medio)",
    descripcion=(
        "Aproxima el Problema de Valor Inicial $y' = f(t, y)$, $y(a) = \\alpha_0$ igualando "
        "Taylor de orden $2$ mediante dos evaluaciones de $f$ por paso (orden $O(h^2)$)."
    ),
    doc_archivo="rk2.md",
    form_key="form_rk2",
    nombre_corto="RK2",
    orden_texto="O(h^2)",
    solver_fn=resolver_rk2,
    columnas_etapas=[("k_1", "k₁"), ("k_2", "k₂")],
    formula_latex_fn=lambda r: (
        rf"k_1 = f(t_i, w_i), \quad "
        rf"k_2 = f\!\left(t_i + \frac{{h}}{{2}},\; w_i + \frac{{h}}{{2}}k_1\right), \quad "
        rf"w_{{i+1}} = w_i + h\,k_2 \qquad \bigl(h = {r['h']:.6g},\; n = {r['n']}\bigr)"
    ),
)

import sympy as sp

# Definir variables simbólicas
t, y = sp.symbols('t y')

# Expresión tal como aparece escrita
f = (
    5
    + 7 * (t - 1)
    + 11 * (y - 1)
    + sp.Rational(1, 2) * (4 * (t - 1)**2 + 13 * (t - 1) * (y - 1) + 18 * (y - 1)**2)
    + sp.Rational(1, 6) * (0 * (t - 1)**3 + 4 * (t - 1)**2 * (y - 1) + 18 * (t - 1) * (y - 1)**2 + 18 * (y - 1)**3)
)

# Mostrar la expresión
print("f(t, y) original:")
sp.pprint(f)

# Si deseas la forma expandida (polinomio simplificado):
f_expandida = sp.expand(f)
print("\nf(t, y) expandida:")
print(sp.latex(f_expandida))


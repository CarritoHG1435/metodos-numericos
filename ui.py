import streamlit as st

st.set_page_config(page_title="Métodos Numéricos", layout="wide")


# 1. Vistas declaradas en ui.py
def metodo_gauss():
    st.title("Eliminación de Gauss")
    st.info("Vista en construcción.")


# Catálogo descriptivo para el índice de la página de inicio
DESCRIPCION_GRUPOS = {
    "Raíces de Ecuaciones": {
        "icono": "📉",
        "proposito": (
            "Encontrar los valores $x$ (reales o complejos) donde una función se anula, es decir, $f(x) = 0$."
        ),
        "abordaje": (
            "Primero verifica si cuentas con un intervalo $[a, b]$ con cambio de signo ($f(a)\\cdot f(b) < 0$) para usar "
            "**métodos cerrados** (Bisección o Falsa Posición, que garantizan convergencia), o si prefieres **métodos abiertos** "
            "(Secante, Newton-Raphson, Punto Fijo o Müller) que parten de 1, 2 o 3 aproximaciones iniciales para converger más rápido. "
            "Para polinomios completos, combina Müller con **Deflación** (Horner) para extraer todas las raíces."
        ),
        "metodos": [
            ("Bisección", "Cerrado · Parte a la mitad $[a, b]$ conservando el subintervalo con cambio de signo."),
            ("Secante", "Abierto · Traza rectas secantes usando dos puntos previos $p_0, p_1$ sin requerir $f'(x)$."),
            ("Falsa Posición", "Cerrado · Usa la intersección de la recta secante manteniendo el cambio de signo."),
            ("Newton-Raphson", "Abierto · Usa la recta tangente con $f'(p_0) \\neq 0$ para lograr convergencia cuadrática."),
            ("Punto Fijo", "Transforma $f(x)=0$ en $x=g(x)$ e itera $p_{i+1}=g(p_i)$ verificando $|g'(x)|<1$."),
            ("Müller", "Abierto · Interpola una parábola por 3 puntos $(p_0, p_1, p_2)$; halla raíces reales y complejas."),
            ("Deflación", "Polinomios · Aplica Müller y división sintética (Horner) hasta reducir a grado 2."),
        ],
    },
    "Interpolación": {
        "icono": "〰️",
        "proposito": (
            "Construir un polinomio o función continua por tramos a partir de puntos conocidos $(x_i, y_i)$ para estimar valores intermedios."
        ),
        "abordaje": (
            "Identifica los nodos $(x_i, f(x_i))$ sin repetir abscisas. Usa **Lagrange**, **Fracciones Divididas** o **Neville** "
            "para obtener o evaluar un único polinomio global cuando tienes pocos puntos; **Hermite** si además conoces las derivadas "
            "$f'(x_i)$ en los nodos; y **Splines Cúbicos** cuando trabajas con muchos datos y necesitas suavidad sin oscilaciones."
        ),
        "metodos": [
            ("Lagrange", "Construye el polinomio interpolante como combinación lineal de polinomios base $L_k(x)$."),
            ("Fracciones divididas", "Forma incremental de Newton mediante tabla de diferencias divididas."),
            ("Hermite", "Ajusta simultáneamente los valores $f(x_i)$ y las derivadas $f'(x_i)$ en cada nodo."),
            ("Neville", "Evalúa de forma recursiva el polinomio interpolante en un punto $x^*$ sin expandir coeficientes."),
            ("Splines Cúbicos", "Ajusta polinomios cúbicos por subintervalos asegurando continuidad en $S, S'$ y $S''$."),
        ],
    },
    "Derivación e Integración": {
        "icono": "⚡",
        "proposito": (
            "Aproximar derivadas $f'(x)$ e integrales definidas $\\int_a^b f(x)\\,dx$ cuando la función solo se conoce en puntos discretos o carece de antiderivada elemental."
        ),
        "abordaje": (
            "En **derivación**, elige fórmulas de 2, 3 o 5 puntos según el número de nodos y el orden de precisión $O(h^k)$ deseado, "
            "y aplica **Extrapolación de Richardson** para combinar pasos $h$ y cancelar términos de error. "
            "En **integración**, parte de reglas simples (Trapecio, Simpson 1/3 o 3/8), usa sus versiones **múltiples/compuestas** con $n$ "
            "subintervalos para reducir el error, o emplea **Romberg**, **Cuadratura Adaptativa** y **Cuadratura Gaussiana** para máxima precisión."
        ),
        "metodos": [
            ("Fórmula de 2 Puntos", "Derivación · Diferencias finitas progresiva/regresiva de orden $O(h)$."),
            ("Fórmula de 3 Puntos", "Derivación · Diferencias centradas o de extremo con error $O(h^2)$."),
            ("Fórmula de 5 Puntos", "Derivación · Aproximación de alta precisión con error $O(h^4)$."),
            ("Extrapolación de Richardson", "Derivación · Combina estimaciones con distintos pasos $h$ para elevar la precisión."),
            ("Regla del Trapecio", "Integración (simple y compuesta) · Aproxima mediante segmentos lineales $P_1(x)$ en $n$ subintervalos."),
            ("Regla de Simpson 1/3", "Integración (simple y compuesta) · Aproxima mediante parábolas $P_2(x)$ en $n = 2k$ (par) subintervalos."),
            ("Regla de Simpson 3/8", "Integración (simple y compuesta) · Aproxima mediante cúbicas $P_3(x)$ en $n = 3k$ (múltiplo de 3) subintervalos."),
            ("Método de Romberg", "Integración · Aplica extrapolación de Richardson sobre el trapecio compuesto."),
            ("Cuadratura Adaptativa", "Integración · Refina automáticamente los subintervalos con mayor error estimado."),
            ("Cuadratura Gaussiana", "Integración · Selecciona nodos y pesos óptimos para exactitud hasta grado $2n-1$."),
        ],
    },
    "Ecuaciones Diferenciales Ordinarias": {
        "icono": "📐",
        "proposito": (
            "Aproximar numéricamente la solución $y(t)$ de un Problema de Valor Inicial (PVI) $y' = f(t, y)$ "
            "con $y(a) = \\alpha_0$ en $[a, b]$, así como EDOs de orden $n$ reducidas a sistemas de primer orden."
        ),
        "abordaje": (
            "Comienza con métodos de **un paso** (**Euler** y **Taylor**) usando el desarrollo en serie de Taylor; "
            "para evitar derivadas de orden superior manteniendo precisión $O(h^2)$–$O(h^4)$, usa **Runge-Kutta** "
            "(**RK2**, **RK3**, **RK4**) o **RKF45** cuando necesites paso adaptativo según una tolerancia $\\varepsilon$. "
            "Para mayor eficiencia usa **métodos multipaso** (**Adams-Bashforth** explícito y **Adams-Moulton** implícito / "
            "predictor–corrector, inicializados con RK4) y reduce **EDOs de orden $n$** a un sistema $\\mathbf{u}' = \\mathbf{f}(t, \\mathbf{u})$."
        ),
        "metodos": [
            ("Euler", "Un paso · Orden $O(h)$; aproxima $y(t_{i+1})$ usando únicamente la pendiente inicial $f(t_i, w_i)$."),
            ("Taylor", "Un paso · Orden $O(h^n)$; utiliza derivadas totales sucesivas $f^{(k)}(t, y)$ por regla de la cadena."),
            ("Runge-Kutta 2 (RK2)", "Un paso · Orden $O(h^2)$ (Punto Medio); iguala a Taylor de orden 2 sin calcular derivadas."),
            ("Runge-Kutta 3 (RK3)", "Un paso · Orden $O(h^3)$; combina tres evaluaciones de $f(t, y)$ por paso."),
            ("Runge-Kutta 4 (RK4)", "Un paso · Orden $O(h^4)$; método clásico de cuatro pendientes y base para multipaso."),
            ("Runge-Kutta-Fehlberg (RKF45)", "Paso adaptativo · Compara RK4 y RK5 con 6 etapas para ajustar dinámicamente el tamaño de paso $h$."),
            ("Adams-Bashforth", "Multipaso explícito · Usa 2, 3 o 4 aproximaciones previas ($w_i, w_{i-1}, \\dots$) calculadas inicialmente con RK4."),
            ("Adams-Moulton", "Multipaso implícito · De 2 o 3 pasos; suele aplicarse en esquema predictor–corrector junto con Adams-Bashforth."),
            ("EDOs de Orden n (Sistemas)", "Orden superior · Reduce $y^{(n)} = F(t, y, y', \\dots, y^{(n-1)})$ a un sistema de $n$ EDOs de 1er orden resuelto vectorialmente."),
        ],
    },
    "Aproximación de Funciones": {
        "icono": "📈",
        "proposito": (
            "Ajustar modelos sencillos (rectas, polinomios, leyes exponenciales/potenciales o combinaciones lineales "
            "de funciones base) a datos discretos $(x_i, y_i)$ o a una función continua $f \\in C[a, b]$ minimizando el error cuadrático."
        ),
        "abordaje": (
            "Para datos discretos con tendencia recta usa **Aproximación Lineal**; si presentan curvatura, emplea "
            "**Aproximación Polinomial** de grado $n < m$. Para relaciones $y = b e^{ax}$ o $y = b x^a$ aplica "
            "**Linealización** con $\\ln$. Si conoces $f(x)$ en todo $[a, b]$, usa **Aproximación Continua** "
            "(cuidado con la matriz de Hilbert en $[0, 1]$), y para modelos con funciones base arbitrarias resuelve "
            "$Z^T Z A = Z^T Y$ mediante **Combinación Lineal**."
        ),
        "metodos": [
            ("Aproximación Lineal", "Discreta · Ajusta $P_1(x) = a_0 + a_1 x$ mediante el sistema normal $2 \\times 2$ y regla de Cramer."),
            ("Aproximación Polinomial", "Discreta · Ajusta $P_n(x) = \\sum_{j=0}^n a_j x^j$ resolviendo el sistema normal $(n+1)\\times(n+1)$."),
            ("Exponencial y Potencial", "Linealización · Transforma $y = b e^{ax}$ y $y = b x^a$ con $\\ln$ para aplicar mínimos cuadrados lineales."),
            ("Aproximación Continua", "Continua · Minimiza $\\int_a^b [f(x) - P_n(x)]^2\\,dx$ con integrales exactas de momentos (matriz de Hilbert en $[0,1]$)."),
            ("Combinación Lineal (ZᵀZ·A = ZᵀY)", "General · Ajusta $g(x) = \\sum_{j=0}^n a_j z_j(x)$ para cualquier base de funciones linealmente independientes."),
        ],
    },
    "Sistemas de Ecuaciones": {
        "icono": "🔢",
        "proposito": (
            "Resolver sistemas de ecuaciones lineales $A\\mathbf{x} = \\mathbf{b}$ para hallar el vector incógnita $\\mathbf{x}$."
        ),
        "abordaje": (
            "Plantea la matriz aumentada $[A \\mid \\mathbf{b}]$, reduce el sistema a una forma triangular superior mediante operaciones "
            "elementales de renglón (cuidando elegir pivotes no nulos) y obtén cada variable mediante sustitución hacia atrás."
        ),
        "metodos": [
            ("Eliminación de Gauss", "Escalonamiento de la matriz aumentada seguido de sustitución regresiva."),
        ],
    },
}


def pagina_inicio():
    st.title("🏠 Bienvenido a Métodos Numéricos")
    st.markdown(
        "Plataforma interactiva para estudiar, calcular y visualizar los métodos numéricos del curso. "
        "Usa el menú lateral o los accesos directos de abajo para abrir cualquier tema."
    )

    with st.container(border=True):
        st.subheader("🧭 Manera general de abordar cualquier método")
        c1, c2, c3, c4 = st.columns(4)
        with c1:
            st.markdown("**1. Plantear el modelo**\n\nDefine $f(x)$, el polinomio, la tabla de datos $(x_i, y_i)$ o la matriz $[A\\mid \\mathbf{b}]$ según el problema.")
        with c2:
            st.markdown("**2. Verificar hipótesis**\n\nComprueba continuidad, derivabilidad, cambio de signo ($f(a)f(b)<0$), $|g'(x)|<1$ o condición de nodos.")
        with c3:
            st.markdown("**3. Elegir parámetros**\n\nFija aproximaciones iniciales ($a, b, p_0, p_1, p_2$), tamaño de paso $h$, tolerancia $\\varepsilon$ y máximo de iteraciones.")
        with c4:
            st.markdown("**4. Analizar resultados**\n\nRevisa la tabla paso a paso, verifica que el error disminuya debajo de $\\varepsilon$ e interpreta la gráfica.")

    st.divider()
    st.subheader("📚 Índice de temas y grupos de métodos")

    secciones = [
        ("Raíces de Ecuaciones", "Raíces de Ecuaciones", True),
        ("Interpolación", "Interpolacion", False),
        ("Derivación e Integración", "Derivacion e integracion", False),
        ("Ecuaciones Diferenciales Ordinarias", "Ecuaciones Diferenciales Ordinarias", False),
        ("Aproximación de Funciones", "Aproximación de Funciones", False),
        ("Sistemas de Ecuaciones", "Sistemas de Ecuaciones", False),
    ]

    for titulo_sec, clave_nav, expandido in secciones:
        info = DESCRIPCION_GRUPOS[titulo_sec]
        paginas_sec = paginas[clave_nav]

        with st.expander(f"{info['icono']} {titulo_sec} ({len(paginas_sec)} métodos)", expanded=expandido):
            st.markdown(f"**Propósito general:** {info['proposito']}")
            st.markdown(f"**Cómo abordarlos:** {info['abordaje']}")
            st.markdown("**Métodos incluidos:**")

            for page_obj, (nombre, resumen) in zip(paginas_sec, info["metodos"]):
                col_link, col_desc = st.columns([0.32, 0.68], vertical_alignment="center")
                with col_link:
                    st.page_link(page_obj, label=nombre, use_container_width=True)
                with col_desc:
                    st.markdown(resumen)


# 2. Navegación organizada por secciones en el sidebar
paginas = {
    "General": [
        st.Page(pagina_inicio, title="Inicio", icon="🏠", default=True),
    ],

    # TODO Punto flotante
    "Raíces de Ecuaciones": [
        st.Page('raices/biseccion.py', title="Bisección", icon="📉"),
        st.Page('raices/secante.py', title="Secante", icon="📉"),
        st.Page('raices/falsa_posicion.py', title='Falsa Posicion', icon='📉'),
        st.Page('raices/newton_rapshon.py', title='Newton - Rapshon', icon="📉"),
        st.Page('raices/punto-fijo.py', title='Punto Fijo', icon="📉"),
        st.Page('raices/muller.py', title='Muller', icon="📉"),
        st.Page('raices/deflacion.py', title='Deflacion', icon="📉"),
    ],

    "Interpolacion": [
        st.Page('interpolacion/lagrange.py', title='Lagrange', icon='〰️'),
        st.Page('interpolacion/fracciones_divididas.py', title='Fracciones divididas', icon='〰️'),
        st.Page('interpolacion/hermite.py', title='Hermite', icon='〰️'),
        st.Page('interpolacion/neville.py', title='Neville', icon='〰️'),
        st.Page('interpolacion/splines.py', title='Splines Cubicos', icon='〰️'),
    ],

    "Derivacion e integracion": [
        st.Page('di_numerica/derivacion/2_puntos.py', title='Fórmula de 2 Puntos', icon='⚡', url_path='2-puntos'),
        st.Page('di_numerica/derivacion/3_puntos.py', title='Fórmula de 3 Puntos', icon='⚡', url_path='3-puntos'),
        st.Page('di_numerica/derivacion/5_puntos.py', title='Fórmula de 5 Puntos', icon='⚡', url_path='5-puntos'),
        st.Page('di_numerica/derivacion/richardson.py', title='Extrapolación de Richardson', icon='⚡'),
        st.Page('di_numerica/integracion/trapecio.py', title='Regla del Trapecio', icon='🧱'),
        st.Page('di_numerica/integracion/simpson13.py', title='Regla de Simpson 1/3', icon='🧱'),
        st.Page('di_numerica/integracion/simpson38.py', title='Regla de Simpson 3/8', icon='🧱'),
        st.Page('di_numerica/integracion/rombert.py', title='Método de Romberg', icon='🧱'),
        st.Page('di_numerica/integracion/cuadratura_adaptiva.py', title='Cuadratura Adaptativa', icon='🧱'),
        st.Page('di_numerica/integracion/cuadratura_gaussiana.py', title='Cuadratura Gaussiana', icon='🧱'),
    ],
    "Ecuaciones Diferenciales Ordinarias": [
        st.Page('edos/euler.py', title='Euler', icon='📐'),
        st.Page('edos/taylor.py', title='Taylor', icon='📐'),
        st.Page('edos/rk2.py', title='Runge-Kutta 2 (RK2)', icon='📐'),
        st.Page('edos/rk3.py', title='Runge-Kutta 3 (RK3)', icon='📐'),
        st.Page('edos/rk4.py', title='Runge-Kutta 4 (RK4)', icon='📐'),
        st.Page('edos/rkf45.py', title='Runge-Kutta-Fehlberg (RKF45)', icon='📐'),
        st.Page('edos/adams_bashforth.py', title='Adams-Bashforth', icon='📐'),
        st.Page('edos/adams_moulton.py', title='Adams-Moulton', icon='📐'),
        st.Page('edos/orden_n.py', title='EDOs de Orden n (Sistemas)', icon='📐'),
    ],
    "Aproximación de Funciones": [
        st.Page('aproximaciones/lineal.py', title='Aproximación Lineal', icon='📈'),
        st.Page('aproximaciones/polinomial.py', title='Aproximación Polinomial', icon='📈'),
        st.Page('aproximaciones/exponencial_potencial.py', title='Exponencial y Potencial', icon='📈'),
        st.Page('aproximaciones/continua.py', title='Aproximación Continua', icon='📈'),
        st.Page('aproximaciones/combinacion_lineal.py', title='Combinación Lineal (ZᵀZ·A = ZᵀY)', icon='📈'),
    ],
    "Sistemas de Ecuaciones": [
        st.Page(metodo_gauss, title="Eliminación de Gauss", icon="🔢"),
    ],
}

# 3. Creas el navegador y ejecutas la página seleccionada
pg = st.navigation(paginas, position="sidebar")

# Controles globales en el sidebar
with st.sidebar:
    st.markdown('### Autores:\n'
                '- Hernandez Carrillo Hugo\n'
                '- Legaria Mendoza Fernando\n')
    st.divider()
    Decimales = st.selectbox("Decimales a mostrar", [4, 6, 8, 10], index=1)

pg.run()

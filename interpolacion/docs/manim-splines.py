"""
Animación explicativa en Manim (Community Edition) sobre Interpolación por Splines Cúbicos.

Sigue exactamente la teoría, fórmulas, ejemplo desarrollado, algoritmo y aplicación
presentes en el proyecto:
  - interpolacion/docs/splines.md
  - interpolacion/metodos/metodo_splines.py
  - interpolacion/splines.py

Uso (desde la raíz del repositorio):
  # Video completo (vista previa rápida 480p15):
  manim -pql interpolacion/docs/manim-splines.py SplinesCubicosCompleto

  # Video completo (alta calidad 1080p60):
  manim -pqh interpolacion/docs/manim-splines.py SplinesCubicosCompleto

  # Escenas individuales:
  manim -pql interpolacion/docs/manim-splines.py Escena1Motivacion
  manim -pql interpolacion/docs/manim-splines.py Escena2DefinicionYCondiciones
  manim -pql interpolacion/docs/manim-splines.py Escena3SistemaTridiagonal
  manim -pql interpolacion/docs/manim-splines.py Escena4EjemploDesarrollado
  manim -pql interpolacion/docs/manim-splines.py Escena5AplicacionProyecto
"""

from __future__ import annotations

import numpy as np
from manim import (
    DOWN,
    DR,
    GRAY_A,
    GRAY_B,
    LEFT,
    RIGHT,
    UL,
    UP,
    WHITE,
    Arrow,
    Axes,
    Brace,
    Circle,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    LaggedStart,
    Line,
    MathTex,
    Polygon,
    ReplacementTransform,
    RoundedRectangle,
    Scene,
    Text,
    Transform,
    VGroup,
    Write,
)

# =============================================================================
# Paleta y datos del proyecto (interpolacion/splines.py y metodo_splines.py)
# =============================================================================
BG_COLOR = "#0e1117"
PANEL_BG = "#262730"
BORDER_COLOR = "#3E4452"
NODE_COLOR = "#00F2A9"
EVAL_COLOR = "#FF4B4B"
ACCENT_CYAN = "#00C0F2"
ACCENT_PURPLE = "#8038FF"
ACCENT_ORANGE = "#FF9F1C"
ACCENT_TEAL = "#2EC4B6"
ACCENT_GOLD = "#FFD166"
TEXT_MUTED = "#B8C2CC"

TRAMO_COLORS = [
    "#00C0F2",
    "#8038FF",
    "#FF9F1C",
    "#2EC4B6",
    "#E71D36",
    "#A8DADC",
]

# Ejemplo desarrollado en interpolacion/docs/splines.md
PUNTOS_EJEMPLO = [(1.0, 2.0), (2.0, 3.0), (3.0, 5.0)]

# Conjunto de datos por defecto en interpolacion/splines.py y metodo_splines.py
PUNTOS_PROYECTO = [
    (1.0, -2.0),
    (1.5, 1.0),
    (2.4, 4.0),
    (3.2, 2.0),
    (4.0, -1.0),
    (4.5, 3.0),
    (6.0, 5.0),
    (6.7, 2.0),
]


# =============================================================================
# Núcleo numérico (réplica exacta de interpolacion/metodos/metodo_splines.py)
# =============================================================================
def calcular_splines(
    puntos: list[tuple[float, float]],
    tipo: str = "natural",
    dy0: float = 0.0,
    dyn: float = 0.0,
) -> dict:
    """Calcula el spline cúbico (natural o sujeto) exactamente como metodo_splines.py."""
    arr = np.array(puntos, dtype=float)
    if len(arr) < 2:
        raise ValueError("Se requieren al menos 2 puntos para construir un spline cúbico.")

    arr = arr[np.argsort(arr[:, 0])]
    px, py = arr[:, 0], arr[:, 1]
    if len(np.unique(px)) != len(px):
        raise ValueError("Los valores de x deben ser distintos entre sí.")

    n = len(arr) - 1
    arr_h = np.diff(px)

    mtx_a = np.zeros((n + 1, n + 1), dtype=float)
    vec_b = np.zeros(n + 1, dtype=float)

    if tipo == "natural":
        mtx_a[0, 0] = 1.0
        mtx_a[n, n] = 1.0
    elif tipo == "sujeto":
        mtx_a[0, 0] = 2.0 * arr_h[0]
        mtx_a[0, 1] = arr_h[0]
        vec_b[0] = (3.0 / arr_h[0]) * (py[1] - py[0]) - 3.0 * float(dy0)
        mtx_a[n, n - 1] = arr_h[n - 1]
        mtx_a[n, n] = 2.0 * arr_h[n - 1]
        vec_b[n] = 3.0 * float(dyn) - (3.0 / arr_h[n - 1]) * (py[n] - py[n - 1])
    else:
        raise ValueError("Tipo de frontera inválido. Usa 'natural' o 'sujeto'.")

    for i in range(1, n):
        mtx_a[i, i - 1] = arr_h[i - 1]
        mtx_a[i, i] = 2.0 * (arr_h[i - 1] + arr_h[i])
        mtx_a[i, i + 1] = arr_h[i]
        vec_b[i] = (
            (3.0 / arr_h[i]) * (py[i + 1] - py[i])
            - (3.0 / arr_h[i - 1]) * (py[i] - py[i - 1])
        )

    arr_c = np.linalg.solve(mtx_a, vec_b)

    tramos = []
    for j in range(n):
        d_j = (arr_c[j + 1] - arr_c[j]) / (3.0 * arr_h[j])
        b_j = ((py[j + 1] - py[j]) / arr_h[j]) - (
            (arr_h[j] / 3.0) * (2.0 * arr_c[j] + arr_c[j + 1])
        )
        tramos.append(
            {
                "x0": float(px[j]),
                "x1": float(px[j + 1]),
                "a": float(py[j]),
                "b": float(b_j),
                "c": float(arr_c[j]),
                "d": float(d_j),
            }
        )

    return {
        "xs": px,
        "ys": py,
        "h": arr_h,
        "A": mtx_a,
        "rhs": vec_b,
        "c": arr_c,
        "tramos": tramos,
    }


def evaluar_tramo(tramo: dict, x_val: float) -> float:
    dx = x_val - tramo["x0"]
    return (
        tramo["a"]
        + tramo["b"] * dx
        + tramo["c"] * (dx**2)
        + tramo["d"] * (dx**3)
    )


def evaluar_spline(tramos: list[dict], x_val: float) -> tuple[int, float]:
    """Devuelve (indice_tramo, S(x_val)) siguiendo _evaluar_spline de interpolacion/splines.py."""
    x_val = float(x_val)
    for idx, tr in enumerate(tramos):
        if (
            tr["x0"] <= x_val <= tr["x1"]
            or idx == len(tramos) - 1
            or (idx == 0 and x_val < tr["x0"])
        ):
            return idx, evaluar_tramo(tr, x_val)
    return 0, 0.0


def evaluar_derivada_extremos(tramos: list[dict]) -> tuple[float, float]:
    """Devuelve (S'(x_0), S'(x_n)) del spline."""
    tr0 = tramos[0]
    trn = tramos[-1]
    dy0 = tr0["b"]
    dxn = trn["x1"] - trn["x0"]
    dyn = trn["b"] + 2.0 * trn["c"] * dxn + 3.0 * trn["d"] * (dxn**2)
    return dy0, dyn


# =============================================================================
# Componentes visuales reutilizables
# =============================================================================
def crear_encabezado(etiqueta: str, titulo: str) -> VGroup:
    badge_txt = Text(etiqueta, font_size=18, color=BG_COLOR, weight="BOLD")
    badge_bg = RoundedRectangle(
        corner_radius=0.1,
        width=badge_txt.width + 0.32,
        height=badge_txt.height + 0.16,
        fill_color=ACCENT_CYAN,
        fill_opacity=1.0,
        stroke_width=0,
    )
    badge = VGroup(badge_bg, badge_txt)
    badge_txt.move_to(badge_bg)

    titulo_txt = Text(titulo, font_size=29, color=WHITE, weight="BOLD")
    fila = VGroup(badge, titulo_txt).arrange(RIGHT, buff=0.25)
    if fila.width > 13.0:
        fila.scale_to_fit_width(13.0)
    fila.to_edge(UP, buff=0.28).to_edge(LEFT, buff=0.55)

    linea = Line(
        LEFT * 6.55,
        RIGHT * 6.55,
        color=BORDER_COLOR,
        stroke_width=1.5,
    ).next_to(fila, DOWN, buff=0.14)
    linea.set_x(0)

    return VGroup(fila, linea)


def crear_tarjeta(
    contenido,
    width: float | None = None,
    height: float | None = None,
    fill_color: str = PANEL_BG,
    stroke_color: str = BORDER_COLOR,
    stroke_width: float = 1.6,
    buff: float = 0.22,
    fill_opacity: float = 0.94,
) -> VGroup:
    w = width if width is not None else contenido.width + 2 * buff
    h = height if height is not None else contenido.height + 2 * buff
    rect = RoundedRectangle(
        corner_radius=0.16,
        width=w,
        height=h,
        fill_color=fill_color,
        fill_opacity=fill_opacity,
        stroke_color=stroke_color,
        stroke_width=stroke_width,
    )
    contenido.move_to(rect.get_center())
    return VGroup(rect, contenido)


def crear_nodos(
    axes: Axes,
    xs,
    ys,
    radius: float = 0.075,
    color: str = NODE_COLOR,
) -> VGroup:
    nodos = VGroup()
    for x, y in zip(xs, ys):
        dot = Dot(
            axes.c2p(float(x), float(y)),
            radius=radius,
            color=color,
            stroke_color=WHITE,
            stroke_width=1.4,
            z_index=5,
        )
        nodos.add(dot)
    return nodos


def crear_curvas_tramos(
    axes: Axes,
    tramos: list[dict],
    stroke_width: float = 3.8,
    colores: list[str] | None = None,
    color_unico: str | None = None,
) -> VGroup:
    paleta = colores or TRAMO_COLORS
    curvas = VGroup()
    for idx, tr in enumerate(tramos):
        col = color_unico if color_unico is not None else paleta[idx % len(paleta)]
        curva = axes.plot(
            lambda x, t=tr: evaluar_tramo(t, x),
            x_range=[tr["x0"], tr["x1"], 0.015],
            color=col,
            stroke_width=stroke_width,
            use_smoothing=True,
        )
        curvas.add(curva)
    return curvas


def crear_diamante(point, size: float = 0.13, color: str = EVAL_COLOR) -> Polygon:
    return Polygon(
        point + UP * size,
        point + RIGHT * size,
        point + DOWN * size,
        point + LEFT * size,
        fill_color=color,
        fill_opacity=1.0,
        stroke_color=WHITE,
        stroke_width=1.6,
        z_index=8,
    )


def crear_vector_tangente(
    axes: Axes,
    x0: float,
    y0: float,
    pendiente: float,
    dx_vis: float = 0.55,
    color: str = ACCENT_GOLD,
) -> Arrow:
    p_ini = axes.c2p(x0, y0)
    p_fin = axes.c2p(x0 + dx_vis, y0 + pendiente * dx_vis)
    vec = p_fin - p_ini
    norma = np.linalg.norm(vec)
    if norma > 1e-6:
        vec = vec / norma * 0.95
    return Arrow(
        p_ini,
        p_ini + vec,
        buff=0,
        color=color,
        stroke_width=3.6,
        max_tip_length_to_length_ratio=0.26,
        z_index=7,
    )


# =============================================================================
# Escena base con todos los bloques pedagógicos
# =============================================================================
class BaseSplinesScene(Scene):
    def setup(self):
        self.camera.background_color = BG_COLOR

    def limpiar_pantalla(self, run_time: float = 0.55):
        if self.mobjects:
            self.play(FadeOut(*self.mobjects), run_time=run_time)

    # -------------------------------------------------------------------------
    # PORTADA
    # -------------------------------------------------------------------------
    def construir_portada(self):
        # Curva decorativa sutil en la parte superior
        eje_deco = Axes(
            x_range=[0.8, 6.9, 1],
            y_range=[-3, 7, 2],
            x_length=11.0,
            y_length=2.1,
            tips=False,
        )
        res = calcular_splines(PUNTOS_PROYECTO, tipo="natural")
        curva_deco = crear_curvas_tramos(eje_deco, res["tramos"], stroke_width=3.2)
        nodos_deco = crear_nodos(eje_deco, res["xs"], res["ys"], radius=0.055)
        banner_visual = VGroup(curva_deco, nodos_deco).move_to(UP * 2.45)

        titulo = Text(
            "Interpolación por Splines Cúbicos",
            font_size=46,
            color=WHITE,
            weight="BOLD",
        ).move_to(UP * 0.72)

        subtitulo = Text(
            "Teoría, sistema tridiagonal, ejemplo paso a paso y aplicación en el proyecto",
            font_size=22,
            color=TEXT_MUTED,
        ).next_to(titulo, DOWN, buff=0.22)

        pasos_info = [
            ("01", "Motivación", "Oscilaciones vs. suavidad", ACCENT_CYAN),
            ("02", "Fórmula y C²", "Definición y 6 condiciones", ACCENT_PURPLE),
            ("03", "Sistema Lineal", "Matriz tridiagonal y coef.", ACCENT_ORANGE),
            ("04", "Aplicación", "Ejemplo + 8 nodos reales", NODE_COLOR),
        ]
        tarjetas = VGroup()
        for num, nom, desc, col in pasos_info:
            t_num = Text(num, font_size=22, color=col, weight="BOLD")
            t_nom = Text(nom, font_size=20, color=WHITE, weight="BOLD")
            t_desc = Text(desc, font_size=15, color=TEXT_MUTED)
            cuerpo = VGroup(t_num, t_nom, t_desc).arrange(DOWN, buff=0.1)
            tarjetas.add(crear_tarjeta(cuerpo, width=2.95, height=1.55, stroke_color=col))

        tarjetas.arrange(RIGHT, buff=0.28).move_to(DOWN * 1.25)

        pie = Text(
            "Proyecto Métodos Numéricos  ·  interpolacion/splines.py",
            font_size=16,
            color=GRAY_B,
        ).to_edge(DOWN, buff=0.35)

        self.play(
            LaggedStart(*[Create(seg) for seg in curva_deco], lag_ratio=0.14),
            LaggedStart(*[FadeIn(n, scale=0.5) for n in nodos_deco], lag_ratio=0.08),
            run_time=1.8,
        )
        self.play(Write(titulo), FadeIn(subtitulo, shift=UP * 0.15), run_time=1.1)
        self.play(
            LaggedStart(*[FadeIn(card, shift=UP * 0.25) for card in tarjetas], lag_ratio=0.15),
            FadeIn(pie),
            run_time=1.2,
        )
        self.wait(2.2)

    # -------------------------------------------------------------------------
    # SECCIÓN 1: MOTIVACIÓN
    # -------------------------------------------------------------------------
    def construir_motivacion(self):
        encabezado = crear_encabezado("1 · MOTIVACIÓN", "¿Por qué usar Splines Cúbicos?")
        self.play(FadeIn(encabezado, shift=DOWN * 0.15), run_time=0.7)

        xs = np.array([p[0] for p in PUNTOS_PROYECTO])
        ys = np.array([p[1] for p in PUNTOS_PROYECTO])

        axes = Axes(
            x_range=[0.5, 7.2, 1],
            y_range=[-5, 14, 3],
            x_length=7.9,
            y_length=4.9,
            axis_config={
                "color": GRAY_A,
                "include_numbers": True,
                "font_size": 19,
                "stroke_width": 1.8,
            },
            tips=False,
        ).move_to(LEFT * 2.25 + DOWN * 0.5)

        etq_x = MathTex("x", font_size=24, color=WHITE).next_to(axes.x_axis.get_right(), DOWN, buff=0.14)
        etq_y = MathTex("y", font_size=24, color=WHITE).next_to(axes.y_axis.get_top(), LEFT, buff=0.14)
        nodos = crear_nodos(axes, xs, ys, radius=0.075)

        # Panel lateral de estado
        def panel_estado(etiqueta, color, cuerpo_texto, nota_tex=None):
            titulo_p = Text(etiqueta, font_size=22, color=color, weight="BOLD")
            parrafos = Text(cuerpo_texto, font_size=17, color=WHITE, line_spacing=1.28)
            elems = [titulo_p, parrafos]
            if nota_tex is not None:
                elems.append(MathTex(nota_tex, font_size=24, color=color))
            bloque = VGroup(*elems).arrange(DOWN, aligned_edge=LEFT, buff=0.26)
            if bloque.width > 4.05:
                bloque.scale_to_fit_width(4.05)
            card = crear_tarjeta(bloque, width=4.45, height=3.85, stroke_color=color)
            card.move_to(RIGHT * 4.35 + DOWN * 0.45)
            return card

        card_datos = panel_estado(
            "Datos del proyecto",
            NODE_COLOR,
            "8 nodos (xᵢ, yᵢ) conocidos\nen el intervalo [1.0, 6.7].\n\nObjetivo: construir una\ncurva suave que pase\nexactamente por todos.",
            nota_tex=r"n + 1 = 8 \text{ puntos}",
        )

        self.play(Create(axes), FadeIn(etq_x), FadeIn(etq_y), run_time=0.9)
        self.play(
            LaggedStart(*[FadeIn(n, scale=0.4) for n in nodos], lag_ratio=0.08),
            FadeIn(card_datos, shift=LEFT * 0.2),
            run_time=1.0,
        )
        self.wait(1.0)

        # Intento 1: Polinomio global (Lagrange grado 7)
        coef_lag = np.polyfit(xs, ys, len(xs) - 1)
        curva_lag = axes.plot(
            lambda x: float(np.polyval(coef_lag, x)),
            x_range=[1.0, 6.7, 0.01],
            color=EVAL_COLOR,
            stroke_width=3.2,
        )
        pico_pt = axes.c2p(5.41, float(np.polyval(coef_lag, 5.41)))
        alerta_pico = Circle(radius=0.35, color=EVAL_COLOR, stroke_width=2.5).move_to(pico_pt)
        lbl_pico = Text("Oscilación ≈ +13.6", font_size=17, color=EVAL_COLOR, weight="BOLD").next_to(
            alerta_pico, LEFT, buff=0.15
        )

        card_lag = panel_estado(
            "1. Polinomio global",
            EVAL_COLOR,
            "Lagrange / Hermite usa un\nsolo polinomio de grado 7.\n\nProblema: al crecer n,\naparecen fuertes\noscilaciones entre nodos.",
            nota_tex=r"P_7(x) \text{ oscila en } [4.5,\, 6.7]",
        )

        self.play(
            ReplacementTransform(card_datos, card_lag),
            Create(curva_lag),
            run_time=1.8,
        )
        self.play(Create(alerta_pico), FadeIn(lbl_pico), run_time=0.7)
        self.wait(1.5)

        # Intento 2: Interpolación lineal por tramos
        segmentos_lin = VGroup(
            *[
                Line(
                    axes.c2p(xs[i], ys[i]),
                    axes.c2p(xs[i + 1], ys[i + 1]),
                    color=ACCENT_ORANGE,
                    stroke_width=3.2,
                )
                for i in range(len(xs) - 1)
            ]
        )
        esquinas = VGroup(
            *[
                Circle(radius=0.22, color=ACCENT_GOLD, stroke_width=2.4).move_to(
                    axes.c2p(xs[i], ys[i])
                )
                for i in [2, 4, 6]
            ]
        )
        card_lin = panel_estado(
            "2. Tramos lineales",
            ACCENT_ORANGE,
            "Unir puntos con rectas\nelimina las oscilaciones.\n\nProblema: genera picos\n(esquinas) donde no\nexiste la derivada.",
            nota_tex=r"\nexists\, S'(x_j) \text{ en nodos}",
        )

        self.play(
            FadeOut(curva_lag),
            FadeOut(alerta_pico),
            FadeOut(lbl_pico),
            ReplacementTransform(card_lag, card_lin),
            LaggedStart(*[Create(s) for s in segmentos_lin], lag_ratio=0.1),
            run_time=1.4,
        )
        self.play(LaggedStart(*[Create(c) for c in esquinas], lag_ratio=0.15), run_time=0.7)
        self.wait(1.4)

        # Solución: Splines cúbicos por tramos
        res_nat = calcular_splines(PUNTOS_PROYECTO, tipo="natural")
        curvas_spline = crear_curvas_tramos(axes, res_nat["tramos"], stroke_width=3.8)
        card_spline = panel_estado(
            "3. Splines Cúbicos",
            ACCENT_CYAN,
            "Un polinomio de grado 3\nen cada subintervalo.\n\nLogra una curva suave C²,\nsin picos ni oscilaciones\nextremas.",
            nota_tex=r"S_j(x) \in C^2([a, b])",
        )

        self.play(
            FadeOut(esquinas),
            ReplacementTransform(card_lin, card_spline),
            ReplacementTransform(segmentos_lin, curvas_spline),
            run_time=1.6,
        )
        self.wait(1.8)

    # -------------------------------------------------------------------------
    # SECCIÓN 2: DEFINICIÓN, FÓRMULA Y CONDICIONES C^2
    # -------------------------------------------------------------------------
    def construir_definicion_y_condiciones(self):
        encabezado = crear_encabezado(
            "2 · FÓRMULA Y TEORÍA", "Definición y Condiciones del Spline Cúbico"
        )
        self.play(FadeIn(encabezado, shift=DOWN * 0.15), run_time=0.7)

        # Paso 2A: Partición del intervalo [a, b] y fórmula S_j(x)
        recta = Line(LEFT * 5.2, RIGHT * 5.2, color=GRAY_A, stroke_width=2.5).move_to(UP * 1.95)
        pos_x = [-5.0, -3.1, -0.9, 1.5, 3.4, 5.0]
        etqs = [r"a = x_0", r"x_1", r"x_j", r"x_{j+1}", r"\cdots", r"x_n = b"]
        marcas = VGroup()
        for px, lab in zip(pos_x, etqs):
            pt = recta.get_center() + RIGHT * px
            if lab == r"\cdots":
                lbl = MathTex(lab, font_size=26, color=TEXT_MUTED).move_to(pt + UP * 0.34)
                marcas.add(lbl)
            else:
                dot = Dot(pt, radius=0.07, color=NODE_COLOR)
                lbl = MathTex(lab, font_size=24, color=WHITE).next_to(dot, UP, buff=0.16)
                marcas.add(VGroup(dot, lbl))

        tramo_resaltado = Line(
            recta.get_center() + RIGHT * pos_x[2],
            recta.get_center() + RIGHT * pos_x[3],
            color=ACCENT_CYAN,
            stroke_width=6.0,
        )
        llave_h = Brace(tramo_resaltado, DOWN, color=ACCENT_GOLD, buff=0.1)
        lbl_h = MathTex(r"h_j = x_{j+1} - x_j", font_size=26, color=ACCENT_GOLD).next_to(
            llave_h, DOWN, buff=0.1
        )

        # Fórmula principal coloreada
        formula = MathTex(
            r"S_j(x) =",
            r"a_j",
            r"+",
            r"b_j",
            r"(x - x_j) +",
            r"c_j",
            r"(x - x_j)^2 +",
            r"d_j",
            r"(x - x_j)^3",
            font_size=38,
        )
        formula[1].set_color(NODE_COLOR)
        formula[3].set_color(ACCENT_CYAN)
        formula[5].set_color(ACCENT_ORANGE)
        formula[7].set_color(ACCENT_PURPLE)

        sub_formula = MathTex(
            r"\text{para } x \in [x_j,\, x_{j+1}], \qquad j = 0, 1, \dots, n - 1",
            font_size=24,
            color=TEXT_MUTED,
        )
        bloque_f = VGroup(formula, sub_formula).arrange(DOWN, buff=0.22)
        tarjeta_f = crear_tarjeta(
            bloque_f, width=11.4, height=2.05, stroke_color=ACCENT_CYAN, stroke_width=2.2
        ).move_to(DOWN * 0.65)

        nota_incog = Text(
            "4 coeficientes por tramo (aⱼ, bⱼ, cⱼ, dⱼ)  →  4n incógnitas totales",
            font_size=21,
            color=ACCENT_GOLD,
        ).next_to(tarjeta_f, DOWN, buff=0.35)

        self.play(Create(recta), FadeIn(marcas), run_time=0.9)
        self.play(Create(tramo_resaltado), FadeIn(llave_h), Write(lbl_h), run_time=0.9)
        self.play(FadeIn(tarjeta_f[0]), Write(formula), FadeIn(sub_formula), run_time=1.3)
        self.play(FadeIn(nota_incog, shift=UP * 0.15), run_time=0.7)
        self.wait(1.6)

        # Transición al Paso 2B: Condiciones a)-f) con demostración gráfica de unión C^2
        self.play(
            FadeOut(recta),
            FadeOut(marcas),
            FadeOut(tramo_resaltado),
            FadeOut(llave_h),
            FadeOut(lbl_h),
            FadeOut(tarjeta_f),
            FadeOut(nota_incog),
            run_time=0.6,
        )

        # Mini-gráfica izquierda mostrando dos tramos uniéndose en x_{j+1}
        res_ej = calcular_splines(PUNTOS_EJEMPLO, tipo="natural")
        mini_axes = Axes(
            x_range=[0.6, 3.4, 1],
            y_range=[1.0, 5.8, 1],
            x_length=4.7,
            y_length=4.2,
            axis_config={"color": GRAY_A, "stroke_width": 1.6, "include_numbers": False},
            tips=False,
        ).move_to(LEFT * 4.1 + DOWN * 0.45)

        s0_curva = mini_axes.plot(
            lambda x: evaluar_tramo(res_ej["tramos"][0], x),
            x_range=[1.0, 2.0, 0.02],
            color=ACCENT_CYAN,
            stroke_width=4.2,
        )
        s1_curva = mini_axes.plot(
            lambda x: evaluar_tramo(res_ej["tramos"][1], x),
            x_range=[2.0, 3.0, 0.02],
            color=ACCENT_PURPLE,
            stroke_width=4.2,
        )
        nodos_mini = crear_nodos(mini_axes, res_ej["xs"], res_ej["ys"], radius=0.085)

        lbl_x0 = MathTex("x_0", font_size=22, color=TEXT_MUTED).next_to(nodos_mini[0], DOWN, buff=0.18)
        lbl_x1 = MathTex("x_{j+1}", font_size=22, color=NODE_COLOR).next_to(nodos_mini[1], DR, buff=0.12)
        lbl_x2 = MathTex("x_n", font_size=22, color=TEXT_MUTED).next_to(nodos_mini[2], UP, buff=0.18)
        lbl_s0 = MathTex("S_j", font_size=24, color=ACCENT_CYAN).move_to(mini_axes.c2p(1.4, 2.9))
        lbl_s1 = MathTex("S_{j+1}", font_size=24, color=ACCENT_PURPLE).move_to(mini_axes.c2p(2.55, 4.7))

        self.play(
            Create(mini_axes),
            Create(s0_curva),
            Create(s1_curva),
            FadeIn(nodos_mini),
            FadeIn(lbl_x0, lbl_x1, lbl_x2, lbl_s0, lbl_s1),
            run_time=1.1,
        )

        # Lista de condiciones a)-f) a la derecha (siguiendo splines.md)
        def fila_cond(letra: str, eq_tex: str, desc: str, color: str) -> VGroup:
            tag = Text(letra, font_size=19, color=color, weight="BOLD")
            eq = MathTex(eq_tex, font_size=24, color=WHITE)
            d = Text(desc, font_size=15, color=TEXT_MUTED)
            top = VGroup(tag, eq).arrange(RIGHT, buff=0.18)
            contenido = VGroup(top, d).arrange(DOWN, aligned_edge=LEFT, buff=0.06)
            return crear_tarjeta(
                contenido,
                width=7.45,
                height=0.98,
                stroke_color=color,
                stroke_width=1.5,
                buff=0.14,
            )

        c_abc = fila_cond(
            "a, b, c)",
            r"S_j(x_j)=f_j \;(\Rightarrow a_j=f_j),\quad S_j(x_{j+1})=S_{j+1}(x_{j+1})=f_{j+1}",
            "Interpolación exacta y continuidad C⁰ en cada nodo interior",
            NODE_COLOR,
        )
        c_d = fila_cond(
            "d)",
            r"S'_j(x_{j+1}) = S'_{j+1}(x_{j+1}), \quad j=0,\dots,n-2",
            "Continuidad de la 1ª derivada (C¹): misma pendiente, sin picos",
            ACCENT_GOLD,
        )
        c_e = fila_cond(
            "e)",
            r"S''_j(x_{j+1}) = S''_{j+1}(x_{j+1}), \quad j=0,\dots,n-2",
            "Continuidad de la 2ª derivada (C²): misma curvatura suave",
            ACCENT_ORANGE,
        )
        c_f = fila_cond(
            "f)",
            r"\text{Natural: } S''(x_0)=S''(x_n)=0 \;\;|\;\; \text{Sujeto: } S'(x_0)=f'(x_0),\; S'(x_n)=f'(x_n)",
            "Condiciones de frontera (aportan las 2 ecuaciones finales)",
            ACCENT_CYAN,
        )

        # Ajustar si alguna ecuación ancha requiere ligero escalado
        for card in [c_abc, c_d, c_e, c_f]:
            if card[1].width > 7.05:
                card[1].scale_to_fit_width(7.05)
                card[1].move_to(card[0].get_center())

        lista_cond = VGroup(c_abc, c_d, c_e, c_f).arrange(DOWN, buff=0.18)
        lista_cond.move_to(RIGHT * 2.55 + DOWN * 0.42)

        # Animar cada condición sincronizada con su geometría en mini_axes
        # a, b, c) C^0
        aro_c0 = Circle(radius=0.22, color=NODE_COLOR, stroke_width=2.8).move_to(nodos_mini[1])
        self.play(FadeIn(c_abc, shift=LEFT * 0.25), Create(aro_c0), run_time=0.9)
        self.wait(0.8)

        # d) C^1 -> Recta tangente compartida en x_{j+1}=2 (pendiente = 1.5)
        tangente = Line(
            mini_axes.c2p(1.45, 3.0 - 1.5 * 0.55),
            mini_axes.c2p(2.55, 3.0 + 1.5 * 0.55),
            color=ACCENT_GOLD,
            stroke_width=3.2,
        )
        lbl_tan = Text("misma tangente", font_size=15, color=ACCENT_GOLD).next_to(
            tangente.get_end(), LEFT, buff=0.15
        ).shift(UP * 0.15)
        self.play(
            FadeOut(aro_c0),
            FadeIn(c_d, shift=LEFT * 0.25),
            Create(tangente),
            FadeIn(lbl_tan),
            run_time=1.0,
        )
        self.wait(0.9)

        # e) C^2 -> Curvatura suave en la vecindad de x_{j+1}
        curv_ring = Circle(radius=0.38, color=ACCENT_ORANGE, stroke_width=2.6).move_to(nodos_mini[1])
        self.play(
            FadeOut(lbl_tan),
            FadeIn(c_e, shift=LEFT * 0.25),
            Create(curv_ring),
            run_time=0.9,
        )
        self.wait(0.8)

        # f) Condiciones de frontera en x_0 y x_n
        frontera_0 = Circle(radius=0.22, color=ACCENT_CYAN, stroke_width=2.8).move_to(nodos_mini[0])
        frontera_n = Circle(radius=0.22, color=ACCENT_CYAN, stroke_width=2.8).move_to(nodos_mini[2])
        self.play(
            FadeOut(curv_ring),
            FadeIn(c_f, shift=LEFT * 0.25),
            Create(frontera_0),
            Create(frontera_n),
            run_time=1.0,
        )
        self.wait(2.0)

    # -------------------------------------------------------------------------
    # SECCIÓN 3: SISTEMA TRIDIAGONAL Y CÁLCULO DE COEFICIENTES
    # -------------------------------------------------------------------------
    def construir_sistema_tridiagonal(self):
        encabezado = crear_encabezado(
            "3 · SISTEMA TRIDIAGONAL", "Cálculo de Coeficientes cⱼ, bⱼ y dⱼ"
        )
        self.play(FadeIn(encabezado, shift=DOWN * 0.15), run_time=0.7)

        # Ecuación interior (i = 1, ..., n-1)
        lbl_int = Text(
            "Al imponer continuidad C⁰, C¹ y C² con hⱼ = xⱼ₊₁ − xⱼ, para cada nodo interior i = 1, …, n − 1:",
            font_size=19,
            color=TEXT_MUTED,
        ).move_to(UP * 2.45)

        eq_interior = MathTex(
            r"h_{i-1} c_{i-1} + 2(h_{i-1} + h_i) c_i + h_i c_{i+1}",
            r"=",
            r"\frac{3}{h_i}(a_{i+1} - a_i) - \frac{3}{h_{i-1}}(a_i - a_{i-1})",
            font_size=28,
            color=WHITE,
        )
        eq_interior[0].set_color(ACCENT_CYAN)
        eq_interior[2].set_color(ACCENT_GOLD)
        card_int = crear_tarjeta(
            eq_interior, width=12.4, height=1.05, stroke_color=ACCENT_CYAN
        ).move_to(UP * 1.55)

        self.play(FadeIn(lbl_int), FadeIn(card_int[0]), Write(eq_interior), run_time=1.2)
        self.wait(1.0)

        # Sistema matricial tridiagonal A c = b (Natural)
        matriz_nat = MathTex(
            r"\begin{bmatrix}"
            r"1 & 0 & 0 & \cdots & 0 \\"
            r"h_0 & 2(h_0+h_1) & h_1 & \cdots & 0 \\"
            r"0 & h_1 & 2(h_1+h_2) & \ddots & \vdots \\"
            r"\vdots & \ddots & \ddots & \ddots & h_{n-1} \\"
            r"0 & \cdots & 0 & 0 & 1"
            r"\end{bmatrix}"
            r"\begin{bmatrix} c_0 \\ c_1 \\ c_2 \\ \vdots \\ c_n \end{bmatrix}"
            r"="
            r"\begin{bmatrix} 0 \\ \alpha_1 \\ \alpha_2 \\ \vdots \\ 0 \end{bmatrix}",
            font_size=25,
            color=WHITE,
        ).move_to(DOWN * 0.45)
        if matriz_nat.width > 12.2:
            matriz_nat.scale_to_fit_width(12.2)

        lbl_mat = Text(
            "Sistema lineal tridiagonal  A · c = b  (ejemplo con frontera natural)",
            font_size=18,
            color=ACCENT_ORANGE,
            weight="BOLD",
        ).next_to(matriz_nat, UP, buff=0.16)

        self.play(FadeIn(lbl_mat), Write(matriz_nat), run_time=1.5)
        self.wait(1.1)

        # Dos tarjetas inferiores comparando frontera Natural vs Sujeto
        nat_t = Text("Spline Natural (libre)", font_size=18, color=NODE_COLOR, weight="BOLD")
        nat_eq = MathTex(r"c_0 = 0, \qquad c_n = 0", font_size=25, color=WHITE)
        card_nat = crear_tarjeta(
            VGroup(nat_t, nat_eq).arrange(DOWN, buff=0.1),
            width=4.3,
            height=1.25,
            stroke_color=NODE_COLOR,
        )

        suj_t = Text("Spline Sujeto (frontera condicionada)", font_size=18, color=ACCENT_PURPLE, weight="BOLD")
        suj_eq = MathTex(
            r"2h_0 c_0 + h_0 c_1 = \frac{3}{h_0}(a_1-a_0) - 3f'(x_0), \quad "
            r"h_{n-1} c_{n-1} + 2h_{n-1} c_n = 3f'(x_n) - \frac{3}{h_{n-1}}(a_n-a_{n-1})",
            font_size=19,
            color=WHITE,
        )
        if suj_eq.width > 7.5:
            suj_eq.scale_to_fit_width(7.5)
        card_suj = crear_tarjeta(
            VGroup(suj_t, suj_eq).arrange(DOWN, buff=0.1),
            width=8.0,
            height=1.25,
            stroke_color=ACCENT_PURPLE,
        )

        fila_fronteras = VGroup(card_nat, card_suj).arrange(RIGHT, buff=0.3).to_edge(DOWN, buff=0.32)
        self.play(FadeIn(card_nat, shift=UP * 0.2), FadeIn(card_suj, shift=UP * 0.2), run_time=1.0)
        self.wait(1.8)

        # Paso 3B: Sustitución directa para b_j y d_j
        self.play(
            FadeOut(lbl_int),
            FadeOut(card_int),
            FadeOut(lbl_mat),
            FadeOut(matriz_nat),
            FadeOut(fila_fronteras),
            run_time=0.6,
        )

        # Flujo de resolución
        p1 = crear_tarjeta(
            VGroup(
                Text("1. Resolver", font_size=18, color=ACCENT_ORANGE, weight="BOLD"),
                MathTex(r"A\mathbf{c} = \mathbf{b}", font_size=30, color=WHITE),
            ).arrange(DOWN, buff=0.1),
            width=3.2,
            height=1.35,
            stroke_color=ACCENT_ORANGE,
        )
        p2 = crear_tarjeta(
            VGroup(
                Text("2. Obtener", font_size=18, color=ACCENT_CYAN, weight="BOLD"),
                MathTex(r"c_0, c_1, \dots, c_n", font_size=28, color=WHITE),
            ).arrange(DOWN, buff=0.1),
            width=3.6,
            height=1.35,
            stroke_color=ACCENT_CYAN,
        )
        p3 = crear_tarjeta(
            VGroup(
                Text("3. Sustituir", font_size=18, color=NODE_COLOR, weight="BOLD"),
                MathTex(r"b_j,\; d_j \;(\text{tramo } j)", font_size=26, color=WHITE),
            ).arrange(DOWN, buff=0.1),
            width=3.6,
            height=1.35,
            stroke_color=NODE_COLOR,
        )
        flujo = VGroup(p1, p2, p3).arrange(RIGHT, buff=0.85).move_to(UP * 1.45)
        f12 = Arrow(p1.get_right(), p2.get_left(), buff=0.12, color=GRAY_A)
        f23 = Arrow(p2.get_right(), p3.get_left(), buff=0.12, color=GRAY_A)

        eq_b = MathTex(
            r"b_j = \frac{a_{j+1} - a_j}{h_j} - \frac{h_j}{3}(2c_j + c_{j+1})",
            font_size=34,
            color=WHITE,
        )
        eq_d = MathTex(
            r"d_j = \frac{c_{j+1} - c_j}{3h_j}",
            font_size=34,
            color=WHITE,
        )
        card_b = crear_tarjeta(eq_b, width=6.7, height=1.75, stroke_color=ACCENT_CYAN)
        card_d = crear_tarjeta(eq_d, width=4.6, height=1.75, stroke_color=ACCENT_PURPLE)
        fila_bd = VGroup(card_b, card_d).arrange(RIGHT, buff=0.45).move_to(DOWN * 0.95)

        nota_rango = MathTex(
            r"a_j = f_j, \qquad j = 0, 1, \dots, n - 1",
            font_size=26,
            color=TEXT_MUTED,
        ).next_to(fila_bd, DOWN, buff=0.42)

        self.play(
            FadeIn(p1),
            Create(f12),
            FadeIn(p2),
            Create(f23),
            FadeIn(p3),
            run_time=1.1,
        )
        self.play(
            FadeIn(card_b[0]),
            Write(eq_b),
            FadeIn(card_d[0]),
            Write(eq_d),
            FadeIn(nota_rango),
            run_time=1.3,
        )
        self.wait(1.8)

    # -------------------------------------------------------------------------
    # SECCIÓN 4: EJEMPLO DESARROLLADO (interpolacion/docs/splines.md)
    # -------------------------------------------------------------------------
    def construir_ejemplo_desarrollado(self):
        encabezado = crear_encabezado(
            "4 · EJEMPLO DESARROLLADO",
            "Spline Natural en (1, 2), (2, 3) y (3, 5)",
        )
        self.play(FadeIn(encabezado, shift=DOWN * 0.15), run_time=0.7)

        # Gráfica derecha en vivo
        axes = Axes(
            x_range=[0.5, 3.6, 1],
            y_range=[0.5, 5.8, 1],
            x_length=5.0,
            y_length=4.7,
            axis_config={
                "color": GRAY_A,
                "include_numbers": True,
                "font_size": 19,
                "stroke_width": 1.8,
            },
            tips=False,
        ).move_to(RIGHT * 3.85 + DOWN * 0.45)

        lbl_x = MathTex("x", font_size=24).next_to(axes.x_axis.get_right(), DOWN, buff=0.12)
        lbl_y = MathTex("S(x)", font_size=24).next_to(axes.y_axis.get_top(), LEFT, buff=0.12)

        res = calcular_splines(PUNTOS_EJEMPLO, tipo="natural")
        nodos = crear_nodos(axes, res["xs"], res["ys"], radius=0.085)
        etqs_pts = VGroup(
            MathTex("(1, 2)", font_size=20, color=NODE_COLOR).next_to(nodos[0], DR, buff=0.1),
            MathTex("(2, 3)", font_size=20, color=NODE_COLOR).next_to(nodos[1], DR, buff=0.1),
            MathTex("(3, 5)", font_size=20, color=NODE_COLOR).next_to(nodos[2], LEFT, buff=0.14),
        )

        self.play(Create(axes), FadeIn(lbl_x, lbl_y), FadeIn(nodos), FadeIn(etqs_pts), run_time=1.0)

        # Columna izquierda: álgebra paso a paso
        paso1_t = Text("Paso 1 · Datos, pasos y frontera natural", font_size=19, color=ACCENT_CYAN, weight="BOLD")
        paso1_eq = MathTex(
            r"h_0 = 1,\; h_1 = 1,\quad a_0 = 2,\; a_1 = 3,\; f_2 = 5",
            font_size=24,
        )
        paso1_fr = MathTex(
            r"S''_0(1) = 0 \Rightarrow c_0 = 0, \qquad S''_1(3) = 0 \Rightarrow c_2 = 0",
            font_size=23,
            color=NODE_COLOR,
        )
        g_paso1 = VGroup(paso1_t, paso1_eq, paso1_fr).arrange(DOWN, aligned_edge=LEFT, buff=0.12)
        g_paso1.move_to(LEFT * 2.75 + UP * 1.95)
        g_paso1.to_edge(LEFT, buff=0.55)

        self.play(FadeIn(g_paso1, shift=RIGHT * 0.2), run_time=1.0)
        self.wait(0.9)

        # Paso 2 · Sistema 3x3 en el nodo interior x_1 = 2
        paso2_t = Text("Paso 2 · Sistema tridiagonal en x₁ = 2", font_size=19, color=ACCENT_ORANGE, weight="BOLD")
        paso2_sys = MathTex(
            r"\begin{bmatrix} 1 & 0 & 0 \\ 1 & 4 & 1 \\ 0 & 0 & 1 \end{bmatrix}"
            r"\begin{bmatrix} c_0 \\ c_1 \\ c_2 \end{bmatrix}"
            r"= \begin{bmatrix} 0 \\ 3 \\ 0 \end{bmatrix}"
            r"\;\Longrightarrow\; 4c_1 = 3 \;\Longrightarrow\; c_1 = \frac{3}{4}",
            font_size=23,
        )
        if paso2_sys.width > 7.2:
            paso2_sys.scale_to_fit_width(7.2)
        g_paso2 = VGroup(paso2_t, paso2_sys).arrange(DOWN, aligned_edge=LEFT, buff=0.14)
        g_paso2.next_to(g_paso1, DOWN, aligned_edge=LEFT, buff=0.35)

        self.play(FadeIn(paso2_t), Write(paso2_sys), run_time=1.3)
        self.wait(1.0)

        # Paso 3 · Coeficientes restantes b_j y d_j
        paso3_t = Text("Paso 3 · Sustitución para bⱼ y dⱼ", font_size=19, color=ACCENT_PURPLE, weight="BOLD")
        paso3_s0 = MathTex(
            r"S_0:\quad b_0 = \frac{3-2}{1} - \frac{1}{3}\!\left(0+\frac{3}{4}\right) = \frac{3}{4}, \quad d_0 = \frac{3/4 - 0}{3} = \frac{1}{4}",
            font_size=22,
            color=ACCENT_CYAN,
        )
        paso3_s1 = MathTex(
            r"S_1:\quad b_1 = \frac{5-3}{1} - \frac{1}{3}\!\left(2\cdot\frac{3}{4}+0\right) = \frac{3}{2}, \quad d_1 = \frac{0 - 3/4}{3} = -\frac{1}{4}",
            font_size=22,
            color=ACCENT_PURPLE,
        )
        for eq in (paso3_s0, paso3_s1):
            if eq.width > 7.2:
                eq.scale_to_fit_width(7.2)
        g_paso3 = VGroup(paso3_t, paso3_s0, paso3_s1).arrange(DOWN, aligned_edge=LEFT, buff=0.12)
        g_paso3.next_to(g_paso2, DOWN, aligned_edge=LEFT, buff=0.35)

        self.play(FadeIn(paso3_t), Write(paso3_s0), Write(paso3_s1), run_time=1.4)
        self.wait(1.0)

        # Graficar S_0(x) y S_1(x)
        curva_s0 = axes.plot(
            lambda x: evaluar_tramo(res["tramos"][0], x),
            x_range=[1.0, 2.0, 0.015],
            color=ACCENT_CYAN,
            stroke_width=4.2,
        )
        curva_s1 = axes.plot(
            lambda x: evaluar_tramo(res["tramos"][1], x),
            x_range=[2.0, 3.0, 0.015],
            color=ACCENT_PURPLE,
            stroke_width=4.2,
        )
        tag_s0 = MathTex("S_0(x)", font_size=22, color=ACCENT_CYAN).move_to(axes.c2p(1.38, 2.8))
        tag_s1 = MathTex("S_1(x)", font_size=22, color=ACCENT_PURPLE).move_to(axes.c2p(2.42, 4.45))

        self.play(Create(curva_s0), FadeIn(tag_s0), run_time=1.0)
        self.play(Create(curva_s1), FadeIn(tag_s1), run_time=1.0)

        # Reemplazar pasos intermedios por el resultado final en tarjeta limpia
        res_t = Text("Spline Cúbico Natural resultante", font_size=20, color=NODE_COLOR, weight="BOLD")
        res_eq = MathTex(
            r"S(x) = \begin{cases}"
            r"2 + \dfrac{3}{4}(x-1) + \dfrac{1}{4}(x-1)^3, & x \in [1, 2] \\[10pt]"
            r"3 + \dfrac{3}{2}(x-2) + \dfrac{3}{4}(x-2)^2 - \dfrac{1}{4}(x-2)^3, & x \in [2, 3]"
            r"\end{cases}",
            font_size=24,
            color=WHITE,
        )
        if res_eq.width > 6.8:
            res_eq.scale_to_fit_width(6.8)

        verif_eq = MathTex(
            r"\text{En } x_1=2:\quad S'_0(2)=S'_1(2)=\frac{3}{2}, \quad S''_0(2)=S''_1(2)=\frac{3}{2}",
            font_size=21,
            color=ACCENT_GOLD,
        )
        if verif_eq.width > 6.8:
            verif_eq.scale_to_fit_width(6.8)

        card_final = crear_tarjeta(
            VGroup(res_t, res_eq, verif_eq).arrange(DOWN, buff=0.25),
            width=7.35,
            height=3.6,
            stroke_color=NODE_COLOR,
            stroke_width=2.0,
        ).move_to(LEFT * 2.8 + DOWN * 0.4)

        # Tangente compartida en (2, 3) con pendiente 3/2
        tan_ej = Line(
            axes.c2p(1.4, 3.0 - 1.5 * 0.6),
            axes.c2p(2.6, 3.0 + 1.5 * 0.6),
            color=ACCENT_GOLD,
            stroke_width=3.0,
        )

        self.play(
            FadeOut(g_paso1),
            FadeOut(g_paso2),
            FadeOut(g_paso3),
            FadeIn(card_final, shift=UP * 0.2),
            Create(tan_ej),
            run_time=1.3,
        )
        self.play(Indicate(nodos[1], color=ACCENT_GOLD, scale_factor=1.6), run_time=0.8)
        self.wait(2.2)

    # -------------------------------------------------------------------------
    # SECCIÓN 5: FLUJO DEL PROYECTO Y APLICACIÓN FINAL
    # -------------------------------------------------------------------------
    def construir_aplicacion_proyecto(self):
        encabezado = crear_encabezado(
            "5 · APLICACIÓN EN EL PROYECTO",
            "Del Algoritmo en Código a la Interfaz Interactiva",
        )
        self.play(FadeIn(encabezado, shift=DOWN * 0.15), run_time=0.7)

        # --- Parte 5A: Flujo exacto del código (metodo_splines.py -> splines.py) ---
        sub_pipe = Text(
            "Flujo implementado en metodo_splines.py y splines.py",
            font_size=21,
            color=TEXT_MUTED,
        ).move_to(UP * 2.4)

        etapas = [
            (
                "1. Validar y ordenar",
                "np.argsort(x)\nAbscisas únicas\n(mín. 2 puntos)",
                NODE_COLOR,
            ),
            (
                "2. Calcular pasos",
                "arr_h[i] =\nx[i+1] - x[i]",
                ACCENT_CYAN,
            ),
            (
                "3. Ensamblar A y b",
                "Frontera 'natural'\no 'sujeto'\n+ filas interiores",
                ACCENT_ORANGE,
            ),
            (
                "4. Resolver sistema",
                "np.linalg.solve\n→ arr_c\n→ arr_b, arr_d",
                ACCENT_PURPLE,
            ),
            (
                "5. Visualizar",
                "Tabla (x,a,b,c,d)\nGráfica Sⱼ(x)\nEvaluar S(x*)",
                EVAL_COLOR,
            ),
        ]

        cajas = VGroup()
        for tit, detalle, col in etapas:
            t1 = Text(tit, font_size=17, color=col, weight="BOLD")
            t2 = Text(detalle, font_size=14, color=WHITE, line_spacing=1.2)
            cuerpo = VGroup(t1, t2).arrange(DOWN, buff=0.14)
            cajas.add(crear_tarjeta(cuerpo, width=2.3, height=2.15, stroke_color=col))

        cajas.arrange(RIGHT, buff=0.35).move_to(UP * 0.45)
        flechas = VGroup(
            *[
                Arrow(
                    cajas[i].get_right(),
                    cajas[i + 1].get_left(),
                    buff=0.06,
                    color=GRAY_A,
                    stroke_width=2.6,
                    max_tip_length_to_length_ratio=0.32,
                )
                for i in range(len(cajas) - 1)
            ]
        )

        # Bloque de pseudo-código limpio (compatible con cualquier versión de Manim)
        codigo_lineas = [
            "df = splines(puntos, tipo='natural', dy0=0.0, dyn=0.0)",
            "arr_c = np.linalg.solve(mtx_A, vec_b)       # Sistema tridiagonal",
            "S_j(x) = a_j + b_j*(x-x_j) + c_j*(x-x_j)^2 + d_j*(x-x_j)^3",
        ]
        bloque_cod = VGroup(
            *[Text(ln, font="Monospace", font_size=16, color=ACCENT_CYAN if i == 0 else GRAY_A) for i, ln in enumerate(codigo_lineas)]
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.14)
        card_cod = crear_tarjeta(
            bloque_cod, width=11.6, height=1.55, fill_color="#161B22", stroke_color=BORDER_COLOR
        ).move_to(DOWN * 2.1)

        self.play(FadeIn(sub_pipe), run_time=0.5)
        self.play(
            LaggedStart(*[FadeIn(c, shift=UP * 0.2) for c in cajas], lag_ratio=0.16),
            LaggedStart(*[Create(f) for f in flechas], lag_ratio=0.16),
            run_time=1.6,
        )
        self.play(FadeIn(card_cod, shift=UP * 0.15), run_time=0.8)
        self.wait(1.8)

        # --- Parte 5B: Aplicación real con los 8 puntos de interpolacion/splines.py ---
        self.play(FadeOut(sub_pipe), FadeOut(cajas), FadeOut(flechas), FadeOut(card_cod), run_time=0.6)

        res_nat = calcular_splines(PUNTOS_PROYECTO, tipo="natural")
        res_suj = calcular_splines(PUNTOS_PROYECTO, tipo="sujeto", dy0=-3.0, dyn=3.0)

        axes = Axes(
            x_range=[0.5, 7.2, 1],
            y_range=[-3.0, 7.5, 2],
            x_length=7.8,
            y_length=4.9,
            axis_config={
                "color": GRAY_A,
                "include_numbers": True,
                "font_size": 19,
                "stroke_width": 1.8,
            },
            tips=False,
        ).move_to(LEFT * 2.3 + DOWN * 0.5)

        lbl_x = MathTex("x", font_size=24).next_to(axes.x_axis.get_right(), DOWN, buff=0.12)
        lbl_y = MathTex("S(x)", font_size=24).next_to(axes.y_axis.get_top(), LEFT, buff=0.12)
        nodos = crear_nodos(axes, res_nat["xs"], res_nat["ys"], radius=0.075)
        curvas_nat = crear_curvas_tramos(axes, res_nat["tramos"], stroke_width=3.8)

        # Tabla compacta de coeficientes (estilo st.dataframe de splines.py)
        cabecera_tab = Text(
            "  x     a      b       c       d",
            font="Monospace",
            font_size=13,
            color=ACCENT_CYAN,
            weight="BOLD",
        )
        filas_txt = [cabecera_tab]
        for j, tr in enumerate(res_nat["tramos"]):
            fila_s = (
                f"{tr['x0']:4.1f} {tr['a']:5.1f} "
                f"{tr['b']:6.2f} {tr['c']:7.2f} {tr['d']:7.2f}"
            )
            filas_txt.append(
                Text(fila_s, font="Monospace", font_size=12.5, color=TRAMO_COLORS[j % len(TRAMO_COLORS)])
            )
        # Último nodo con N/A en b y d (tal como metodo_splines.py)
        filas_txt.append(
            Text(
                f"{res_nat['xs'][-1]:4.1f} {res_nat['ys'][-1]:5.1f}    N/A    0.00     N/A",
                font="Monospace",
                font_size=12.5,
                color=TEXT_MUTED,
            )
        )
        titulo_tab = Text("Coeficientes por tramo (Natural)", font_size=17, color=WHITE, weight="BOLD")
        tabla_grp = VGroup(titulo_tab, VGroup(*filas_txt).arrange(DOWN, aligned_edge=LEFT, buff=0.1)).arrange(
            DOWN, aligned_edge=LEFT, buff=0.18
        )
        card_tabla = crear_tarjeta(
            tabla_grp, width=4.6, height=4.4, stroke_color=ACCENT_CYAN
        ).move_to(RIGHT * 4.35 + DOWN * 0.45)

        self.play(Create(axes), FadeIn(lbl_x, lbl_y), FadeIn(nodos), run_time=0.9)
        self.play(
            LaggedStart(*[Create(seg) for seg in curvas_nat], lag_ratio=0.18),
            FadeIn(card_tabla, shift=LEFT * 0.2),
            run_time=2.0,
        )
        self.wait(1.6)

        # Comparación visual: Natural vs. Sujeto (S'(x_0) = -3, S'(x_n) = 3)
        curvas_nat_fantasma = crear_curvas_tramos(
            axes, res_nat["tramos"], stroke_width=2.2, color_unico=GRAY_B
        )
        curvas_nat_fantasma.set_stroke(opacity=0.45)
        curvas_suj = crear_curvas_tramos(axes, res_suj["tramos"], stroke_width=3.8)

        vec_suj_0 = crear_vector_tangente(axes, 1.0, -2.0, -3.0, dx_vis=0.35, color=ACCENT_GOLD)
        vec_suj_n = crear_vector_tangente(axes, 6.7, 2.0, 3.0, dx_vis=0.35, color=ACCENT_GOLD)
        lbl_v0 = MathTex(r"S'(x_0)=-3", font_size=20, color=ACCENT_GOLD).next_to(
            vec_suj_0.get_end(), RIGHT, buff=0.08
        )
        lbl_vn = MathTex(r"S'(x_n)=3", font_size=20, color=ACCENT_GOLD).next_to(
            vec_suj_n.get_end(), LEFT, buff=0.12
        )

        card_comp = crear_tarjeta(
            VGroup(
                Text("Comparación de frontera", font_size=19, color=ACCENT_GOLD, weight="BOLD"),
                Text("• Gris: Spline Natural", font_size=16, color=TEXT_MUTED),
                MathTex(r"S''(x_0) = S''(x_n) = 0", font_size=21, color=TEXT_MUTED),
                Text("• Color: Spline Sujeto", font_size=16, color=ACCENT_CYAN),
                MathTex(r"S'(x_0)=-3,\;\; S'(x_n)=3", font_size=22, color=ACCENT_GOLD),
                Text(
                    "Las pendientes fijas en los\nextremos modifican la forma\nlocal manteniendo C².",
                    font_size=15,
                    color=WHITE,
                    line_spacing=1.2,
                ),
            ).arrange(DOWN, aligned_edge=LEFT, buff=0.16),
            width=4.6,
            height=4.4,
            stroke_color=ACCENT_GOLD,
        ).move_to(RIGHT * 4.35 + DOWN * 0.45)

        self.add(curvas_nat_fantasma)
        self.play(
            ReplacementTransform(card_tabla, card_comp),
            Transform(curvas_nat, curvas_suj),
            Create(vec_suj_0),
            Create(vec_suj_n),
            FadeIn(lbl_v0, lbl_vn),
            run_time=1.8,
        )
        self.wait(1.8)

        # Volver al Spline Natural para evaluar S(x*) en x* = 2.0 (ejemplo de splines.py)
        curvas_nat_restauradas = crear_curvas_tramos(axes, res_nat["tramos"], stroke_width=3.8)
        self.play(
            FadeOut(curvas_nat_fantasma),
            FadeOut(vec_suj_0),
            FadeOut(vec_suj_n),
            FadeOut(lbl_v0),
            FadeOut(lbl_vn),
            Transform(curvas_nat, curvas_nat_restauradas),
            run_time=1.1,
        )

        x_star = 2.0
        idx_tr, y_star = evaluar_spline(res_nat["tramos"], x_star)
        pt_eval = axes.c2p(x_star, y_star)
        pt_x_axis = axes.c2p(x_star, 0.0)
        pt_y_axis = axes.c2p(0.5, y_star)

        linea_v = DashedLine(pt_x_axis, pt_eval, color=EVAL_COLOR, stroke_width=2.4)
        linea_h = DashedLine(pt_y_axis, pt_eval, color=EVAL_COLOR, stroke_width=2.4)
        marcador_eval = crear_diamante(pt_eval, size=0.13, color=EVAL_COLOR)
        etq_eval = MathTex(
            r"(2.0,\; 3.2110)",
            font_size=21,
            color=EVAL_COLOR,
        ).next_to(marcador_eval, UL, buff=0.12)

        card_eval = crear_tarjeta(
            VGroup(
                Text("Evaluación en un punto", font_size=19, color=EVAL_COLOR, weight="BOLD"),
                MathTex(r"x^* = 2.0 \in [1.5,\, 2.4]", font_size=23, color=WHITE),
                Text(f"Se selecciona el tramo S₁(x):", font_size=16, color=TRAMO_COLORS[idx_tr]),
                MathTex(
                    r"S_1(x) = 1 + 5.44(x-1.5)",
                    font_size=20,
                    color=WHITE,
                ),
                MathTex(
                    r"- 1.67(x-1.5)^2 - 0.75(x-1.5)^3",
                    font_size=20,
                    color=WHITE,
                ),
                crear_tarjeta(
                    MathTex(
                        rf"S(2.0) = {y_star:.6f}",
                        font_size=26,
                        color=NODE_COLOR,
                    ),
                    width=3.9,
                    height=0.75,
                    fill_color="#122821",
                    stroke_color=NODE_COLOR,
                    buff=0.1,
                ),
            ).arrange(DOWN, aligned_edge=LEFT, buff=0.16),
            width=4.6,
            height=4.4,
            stroke_color=EVAL_COLOR,
        ).move_to(RIGHT * 4.35 + DOWN * 0.45)

        self.play(
            ReplacementTransform(card_comp, card_eval),
            Indicate(curvas_nat[idx_tr], color=ACCENT_GOLD, scale_factor=1.08),
            run_time=1.0,
        )
        self.play(
            Create(linea_v),
            Create(linea_h),
            FadeIn(marcador_eval, scale=0.4),
            FadeIn(etq_eval),
            run_time=1.1,
        )
        self.wait(2.2)

    # -------------------------------------------------------------------------
    # CIERRE
    # -------------------------------------------------------------------------
    def construir_cierre(self):
        titulo = Text(
            "Resumen: Interpolación por Splines Cúbicos",
            font_size=36,
            color=WHITE,
            weight="BOLD",
        ).move_to(UP * 2.45)

        puntos_clave = VGroup(
            Text("1. Polinomios cúbicos locales Sⱼ(x) evitan las oscilaciones de alto grado.", font_size=22, color=ACCENT_CYAN),
            Text("2. Garantizan suavidad C² en cada nodo interior (valor, pendiente y curvatura).", font_size=22, color=NODE_COLOR),
            Text("3. Se resuelven de forma eficiente mediante un sistema lineal tridiagonal A·c = b.", font_size=22, color=ACCENT_ORANGE),
            Text("4. La frontera Natural o Sujeta define el comportamiento en los extremos.", font_size=22, color=ACCENT_PURPLE),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.32)

        card_res = crear_tarjeta(
            puntos_clave, width=12.4, height=3.4, stroke_color=ACCENT_CYAN, stroke_width=2.0
        ).move_to(UP * 0.05)

        refs = Text(
            "Archivos del proyecto:  splines.md   ·   metodo_splines.py   ·   splines.py",
            font_size=18,
            color=TEXT_MUTED,
        ).move_to(DOWN * 2.45)

        self.play(Write(titulo), run_time=0.9)
        self.play(FadeIn(card_res[0]), run_time=0.5)
        self.play(
            LaggedStart(*[FadeIn(p, shift=RIGHT * 0.25) for p in puntos_clave], lag_ratio=0.28),
            run_time=1.8,
        )
        self.play(FadeIn(refs), run_time=0.7)
        self.wait(2.4)


# =============================================================================
# Escenas listas para renderizar con Manim
# =============================================================================
class SplinesCubicosCompleto(BaseSplinesScene):
    """Presentación completa con todo el flujo: teoría, fórmulas, ejemplo y aplicación."""

    def construct(self):
        self.construir_portada()
        self.limpiar_pantalla()

        self.construir_motivacion()
        self.limpiar_pantalla()

        self.construir_definicion_y_condiciones()
        self.limpiar_pantalla()

        self.construir_sistema_tridiagonal()
        self.limpiar_pantalla()

        self.construir_ejemplo_desarrollado()
        self.limpiar_pantalla()

        self.construir_aplicacion_proyecto()
        self.limpiar_pantalla()

        self.construir_cierre()


class Escena1Motivacion(BaseSplinesScene):
    def construct(self):
        self.construir_motivacion()


class Escena2DefinicionYCondiciones(BaseSplinesScene):
    def construct(self):
        self.construir_definicion_y_condiciones()


class Escena3SistemaTridiagonal(BaseSplinesScene):
    def construct(self):
        self.construir_sistema_tridiagonal()


class Escena4EjemploDesarrollado(BaseSplinesScene):
    def construct(self):
        self.construir_ejemplo_desarrollado()


class Escena5AplicacionProyecto(BaseSplinesScene):
    def construct(self):
        self.construir_aplicacion_proyecto()

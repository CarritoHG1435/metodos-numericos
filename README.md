# Métodos Numéricos — Plataforma Interactiva

Aplicación web desarrollada en **Python + Streamlit** para estudiar, calcular y visualizar los métodos numéricos del curso. Cada módulo incluye su fundamento teórico en LaTeX, implementación numérica, tablas paso a paso y gráficas interactivas con **Plotly**.

---

## Temas y métodos incluidos (39 módulos en 6 secciones)

### 💻 Fundamentos y Errores
* **Punto Flotante y Errores:** conversor Decimal $\leftrightarrow$ IEEE 754 (32 y 64 bits), casos especiales, error absoluto/relativo, cifras significativas y aritmética decimal de $k$ dígitos (corte vs. redondeo).

### 📉 Raíces de Ecuaciones
* **Bisección** y **Falsa Posición** (métodos cerrados).
* **Secante**, **Newton-Raphson** y **Punto Fijo** (métodos abiertos).
* **Aceleración $\Delta^2$ de Aitken y Método de Steffensen** (convergencia cuadrática sin derivadas).
* **Müller** y **Deflación (Horner)** (raíces reales y complejas de polinomios).

### 〰️ Interpolación
* **Lagrange**, **Fracciones Divididas de Newton** y **Neville**.
* **Interpolación de Hermite** (valores y derivadas en nodos).
* **Splines Cúbicos** (trazadores naturales y sujetos).

### ⚡ Derivación e Integración Numérica
* **Derivación:** Fórmulas de **2, 3 y 5 Puntos** y **Extrapolación de Richardson**.
* **Integración 1D:** **Trapecio**, **Simpson 1/3**, **Simpson 3/8** (simples y compuestos), **Romberg**, **Cuadratura Adaptativa** (con árbol de subdivisión) y **Cuadratura Gaussiana** (Gauss-Legendre).
* **Integración Múltiple:** **Simpson 1/3 compuesto en 2 y 3 variables** (límites constantes y variables, con visualización 3D).

### 📐 Ecuaciones Diferenciales Ordinarias (EDOs)
* **Un paso:** **Euler**, **Taylor** (orden $n$ simbólico), **Runge-Kutta 2, 3 y 4** y **Runge-Kutta-Fehlberg (RKF45)** con paso adaptativo.
* **Multipaso:** **Adams-Bashforth** (explícito) y **Adams-Moulton** (predictor–corrector).
* **Orden superior:** **EDOs de Orden $n$** reducidas a sistemas de primer orden con plano fase.

### 📈 Aproximación de Funciones (Mínimos Cuadrados)
* **Aproximación Lineal** ($2\times 2$ y Cramer) y **Polinomial Discreta**.
* **Aproximación Exponencial y Potencial** por linealización logarítmica.
* **Aproximación Polinomial Continua** ($\int_a^b [f(x)-P_n(x)]^2\,dx$ y matriz de Hilbert en $[0, 1]$).
* **Combinación Lineal de Funciones l.i.** ($Z^T Z A = Z^T Y$).

---

## Instalación y ejecución

```bash
# 1. Crear y activar un entorno virtual (opcional pero recomendado)
python -m venv .venv
source .venv/bin/activate      # En Windows: .venv\Scripts\activate

# 2. Instalar dependencias
pip install -r requirements.txt

# 3. Ejecutar la aplicación
streamlit run ui.py
```

---

## Estructura del proyecto

```text
metodos-numericos/
├── ui.py                    # Punto de entrada y navegación Streamlit
├── requirements.txt         # Dependencias de Python
├── punto_flotante/          # IEEE 754 y análisis de errores
├── raices/                  # Métodos de búsqueda de raíces y aceleración
├── interpolacion/           # Interpolación polinomial y splines cúbicos
├── di_numerica/             # Derivación e integración numérica (1D, 2D, 3D)
├── edos/                    # Solucionadores de EDOs de 1er orden y orden n
├── aproximaciones/          # Mínimos cuadrados discretos y continuos
├── formularios/             # Formularios de estudio en LaTeX y PDF
└── util/                    # Utilidades compartidas de graficación y parseo
```

---

## Autores
* **Hernandez Carrillo Hugo**
* **Legaria Mendoza Fernando**

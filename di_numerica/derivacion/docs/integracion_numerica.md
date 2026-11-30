Para obtener las aproximaciones a una integral se utiliaran polinomios interpolantes, para aproximar a la funcion f(x) que se desea integrar
![Grafica de interpolacion de la funcion](imagen.png)
$$
    \int^a_b f(x) dx \approx \int _a^b P(x) dx
$$

los metodos se obtendran considerando a P(x) con 2, 3 y 5 puntos.

|Num Puntos|Metodo |
| --- | --- | 
| 2 | Trapecio | 
| 3 | Simpson 1/3 |
| 4 | Simpson 3/8 | 

## Metodo del trapecio
Consideremos $(x_0, f_0)$ y $(x_1, f_1)$
![Grafica del planteamiento del problema](imagen.png)
$$
P(x) = \frac{x - x_1}{x_0 - x_1} f_0 + \frac{x - x_0}{x_1 - x_0} f_1 \\[6pt]
\text{Si } h = x_1 - x_0 \rightarrow \\[6pt]
P(x) = \frac{x - x_1}{-h} f_0 + \frac{x - x_0}{h} f_1 \\[10pt]
\begin{aligned}
\int_{x_0}^{x_1} P(x) \, dx &= \int_{x_0}^{x_1} \frac{x - x_1}{-h} f_0 \, dx + \int_{x_0}^{x_1} \frac{x - x_0}{h} f_1 \, dx \\[6pt]
&= \frac{-f_0}{h} \left. \frac{(x - x_1)^2}{2} \right|_{x_0}^{x_1} + \frac{f_1}{h} \left. \frac{(x - x_0)^2}{2} \right|_{x_0}^{x_1} \\[6pt]
&= -\frac{f_0}{2h} \left[ 0 - (x_0 - x_1)^2 \right] + \frac{f_1}{2h} \left[ (x_1 - x_0)^2 - 0 \right] \\[6pt]
&= -\frac{f_0}{2h} (-h^2) + \frac{f_1}{2h} (h^2) \\[6pt]
&= \frac{f_0 h}{2} + \frac{f_1 h}{2}
\end{aligned} \\[10pt]
\therefore \int_{x_0}^{x_1} P(x) \, dx = \frac{h}{2} [f_0 + f_1]
$$

## Metodo de simpson 1/3

Ahora obtendremos el polinimio interpolante desde x0 hasta x2

$$
    P(x) = f_0 \frac{(x - x_1)(x - x_2)}{(x_0 - x_1)(x_0 - x_2)} + f_1 \frac{(x - x_0)(x - x_2)}{(x_1 - x_0)(x_1 - x_2)} + f_2 \frac{(x - x_0)(x - x_1)}{(x_2 - x_0)(x_2 - x_1)}
$$
    
Considerando que los puntos $x_i$ estan igualmente espaciados $h = x_1 - x_0,  h = x_2 - x_1$

$$
    P(x) = \frac{f_0}{2h^2}(x-x_1)(x-x_2) - \frac{f_1}{h^2}(x-x_0)(x-x_2) + \frac{f_2}{2h^2}(x-x_0)(x-x_1) \\[8pt]
    \rightarrow \begin{aligned}
    \int_{x_0}^{x_2} P(x) \, dx &= \frac{f_0}{2h^2} \int_{x_0}^{x_2} (x-x_1)(x-x_2) \, dx - \frac{f_1}{h^2} \int_{x_0}^{x_2} (x-x_0)(x-x_2) \, dx + \frac{f_2}{2h^2} \int_{x_0}^{x_2} (x-x_0)(x-x_1) \, dx \\[8pt]  
    &= \frac{f_0}{2h^2} \int_{x_0}^{x_2} \left[(x-x_1)^2 - h(x-x_1)\right] dx - \frac{f_1}{h^2} \int_{x_0}^{x_2} \left[(x-x_0)^2 - 2h(x-x_0)\right] dx + \frac{f_2}{2h^2} \int_{x_0}^{x_2} \left[(x-x_0)^2 - h(x-x_0)\right] dx \\[8pt]
    &= \frac{f_0}{2h^2} \left[ \frac{(x-x_1)^3}{3} - \frac{h(x-x_1)^2}{2} \right]_{x_0}^{x_2} - \frac{f_1}{h^2} \left[ \frac{(x-x_0)^3}{3} - \frac{2h(x-x_0)^2}{2} \right]_{x_0}^{x_2} + \frac{f_2}{2h^2} \left[ \frac{(x-x_0)^3}{3} - \frac{h(x-x_0)^2}{2} \right]_{x_0}^{x_2} \\[8pt]
    &= \frac{f_0}{2h^2} \left[ \frac{h^3}{3} - \frac{h(h^2)}{2} - \left\{ -\frac{h^3}{3} - \frac{h^3}{2} \right\} \right] - \frac{f_1}{h^2} \left[ \frac{8h^3}{3} - \frac{2h(4h^2)}{2} - \{0\} \right] + \frac{f_2}{2h^2} \left[ \frac{8h^3}{3} - \frac{h(4h^2)}{2} - \{0\} \right] \\[8pt]
    &= \frac{h}{3} f_0 + \frac{4h}{3} f_1 + \frac{h}{3} f_2
    \end{aligned} \\[10pt]
    \int_{x_0}^{x_2} P(x) \, dx = \frac{h}{3} [f_0 + 4f_1 + f_2] \\[8pt]
    \therefore \boxed{\int_{x_0}^{x_2} f(x) \, dx \approx \frac{h}{3} [f_0 + 4f_1 + f_2]}
$$

## Integracion numerica compuesta

Para obtener una aproximacion a
$$
    \int^a_b f(x) dx 
$$

Se particiona el intervalo $[a,b]$ en n subintervalos de igual tamaño

$$
    x_0 = a, h = \frac{b-a}{n}, \\
    x_1 = x_0 + h \\ 
    x_2 = x_0 + 2h \\ 
    \vdots \\ 
    x_n = x_0 + nh \\ \space \\ = x_0 + n \left(\frac{b-a}{n} \right) = x_0 + b - a = a + b - a = b
$$

Por ejemplo para $[a,b] = [2,12], n=20$
$$
    h = \frac{12-2}{20} = \frac{10}{20} = \frac 12 = 0.5 \\
    \rightarrow x_0 = 2, x_1 = 2.5, x_2 = 3, x_3 = 3.5, x_4 = 4.0, x_5 = 4.5, x_6 = 5, x_7 = 5.5, \dots , x_{20} = 12
$$

## Metodo del trapecio compuesto

![Representacion grafica del metodo](image.png)

$$
    \begin{aligned}
    \int_{x_0}^{x_n} f(x) \, dx &= \sum_{i=0}^{n-1} A_i \\[6pt]
    &= I_0 + I_1 + \cdots + I_{n-1} \\[6pt]
    &\approx \frac{h}{2} (f_0 + f_1) + \frac{h}{2}(f_1 + f_2) + \cdots + \frac{h}{2}(f_{n-1} + f_n) \\[6pt]
    &= \frac{h}{2} [f_0 + 2f_1 + 2f_2 + \cdots + 2f_{n-1} + f_n]
    \end{aligned} \\[12pt]
    \boxed{\int_{x_0}^{x_n} f(x) \, dx \approx \frac{h}{2} \left[ f_0 + 2 \sum_{i=1}^{n-1} f_i + f_n \right]}
$$

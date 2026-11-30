# Derivacion e Integracion numerica

## Formula de dos puntos

Sean $(x_0, f_0)$ y  $(x_1,f_1)$ dos puntos correspondientes a $f(x) \in C'_{[a,b]}, x_0 , x_1 \in [a,b]$

La pirmer derivada de $f(x)$ en $x_0$ se puede aproximar por medio de

$$
    f'(x_0) \approx \frac{f(x0 + h) - f(x_0)}{h} = \frac{f(x_1) - f(x_0)}{x_1-x_0}
$$

### Serie de Taylor

Sea f una funcion con sus n+1 derivadas existentes en [a,b]

El desarrollo de Taylor de f(x) alrededor de $x_0 \in [a,b]$ es:

$$
    f(x) = f(x_0) + (x - x_0) f'(x_0) + \frac{(x-x_0)^2}{2!} \cdot f''(x_0) + \dots + \frac{(x-x_0)^n}{n!}\cdot f^{(n)}(x_0) + \frac{(x-x_0)^{n+1}}{(n+1)!}\cdot f^{(n+1)} (\xi (x)) \\
    \xi (x) \in [x_0,x], [x,x_0]
$$

Ejemplo: Obtenga el desarrollo de Taylor de corden 6 para $f(x) = \sin (x)$ alrededor de $x_0 = 0$.

Sol.
|i| $f^{(i)}(x)$ | $f^{(i)}(x_0)$|
| --- | --- | --- |
| 0 | $\sin (x)$ | 1 |
| 1 | $\cos (x)$ | 1 | 
| 2 | $-\sin (x)$ | 0|
| 3 | $-\cos (x)$ | -1|
| 4 | $\sin (x)$ | 0 |
| 5 | $\cos (x)$ | 1| 
| 6 | $-\sin (x)$ | 0 | 
$$
\therefore f(x) = 0 + (x-0)(1) + \frac{(x-0)^2}{2!}\cdot 0 + \frac{(x-0)3}{3!}\cdot (-1) + \frac{(x-0)^4}{4!}0 + \frac{(x-0^5)}{5!} 1 + \frac{(x-0)^6}{6!} 0 + \frac{(x-0)^7}{7!}(- \cos (\xi(x))) \\ \space \\ 
f(x) = x - \frac{x^2}{3!} + \frac{x^5}{5!} + \text{error} \\ \space \\ 
\therefore f(x) \approx \frac x1 - \frac{x^3}{3!} + \frac{x^5}{5!}
$$

En general 

$$
    f(x) = \sum ^ \infty _ {i = 0} \frac{x^{(2i-1)!}}{2i - 1}(-1)^{i+1}
$$

Usemos esta serie para probar  $\sin (0.4)$

$$
    \sin (0.4) \approx \frac{0.4} 1 - \frac{(0.4)^3} 6 + \frac{0.4^5}{120} - \frac{0.4^7}{5040} + \dots \\ \space \\
    sen(0.4) \approx 0.38941944
$$

Cuando el desarrollo de Taylor es alredeor del $x_0 = 0$ se llama seria de Maclaurin
Ahora calculamos la cote del error para esta ultima aproximacion
$$
    E = \frac{|f^{(x)}(\xi (x))|}{10!}(x-x_0)^{10} \\ \space \\ 
    - \left|\frac{-\sin ( \xi (x))}{10!}(x-x_0)^{10} \right| \\ \space \\ 
    \le \frac 1{10!} (x-x_0)^{10} = \frac{|x^{10}|}{10!}
$$

Por lo tanto la cota del error en x = 0.4 es: 

$$
    E = \frac{0.4^{10}}{10!} = 2.8896 \times 10 ^{-11}
$$

Ejemplo: Obtenga la serie de Maclaurin para $f(x) = e^x$, hasta $x^9$

Solucion:

$$
e^x \approx \frac{e^0}{0!} + \frac{e^0}{1!}x + \frac{e^0}{2!}x^2 + \frac{e^0}{3!}x^3 + \frac{e^0}{4!}x^4 + \frac{e^0}{5!}x^5 + \frac{e^0}{6!}x^6 + \frac{e^0}{7!}x^7 + \frac{e^0}{8!}x^8 + \frac{e^0}{9!}x^9
$$

Ahora apliquemos Taylor para aproximar $f'(x_0)$

$$
    f(x) = f(x_0) + (x-x_0) f'(x0) + err \\ \space \\
    \therefore f'(x) = \frac{f(x) = f(x0)} {x-x_0} + err \\ \space \\ 
    \text{Si } x = x_0 + h \rightarrow \\ \space \\
    f'(x_0) \approx \frac{f(x_0 + h) - f(x_0)}{x_0 + h - x_0} = \frac{f(x_0 + h) - f(x_0)}h \\ \space \\ 
    \text{y error } = \frac{(x_0 + h - x_0)^2)}{2!} f''(\xi(x)) \\ \space \\ 
    = \frac{h^2}2 f''(\xi(x_0))
$$

Formula de 2 puntos para $f'(x_0)$
$$
    f'(x_0) \approx \frac{f(x_0 - h) - f(x_0)}h \\ \space \\
    f'(x_0) \approx \frac{f(x_0 + h) - f(x_0)}h \\ \space \\
    err = \frac{h^2}2 |f''(\xi(x))|, x \in (x_0, x_0 + h)
$$

Formula de 3 puntos para 3 puntos igualmente espaciados $x_0, x_1 = x_0 + h, x_2 = x_0 + 2h$
Aproximacion de f' en $x_0$
Obtengamos el polinomio interpolante de lagrange en $(x_0, f_0), (x_1, f_1) y (x_2, f_2)$


$$
P(x) = \frac{(x - x_1) (x - x_2)} {\underbrace{(x_0 - x_1)}_{-h} \underbrace{( x_0 - x_2)}_{-2h}} f_0 + \frac{(x-x_0) (x-x_2)}{\underbrace{(x_1-x_0)}_{h} \underbrace{(x_1-x_2)}_{-h}}f_1 + \frac{(x-x_0)(x-x_1)}{\underbrace{(x_2 -x_0)}_{2h} \underbrace{(x_2 - x_1)}_{h}}f_2 \\ \space \\ 
f(x) \approx P(x) = \frac{(x-x_1)(x-x_2)}{2h^2)} f_0 - \frac{(x-x_0) (x-x_2)}{h^2} f_1 + \frac{(x - x_0)(x-x_1)}{2h^2} f_2 \\ \space \\
= \frac{(x-x_1)(x-x_1 - h)}{2h^2)} f_0 - \frac{(x-x_0) (x-x_0 - 2h)}{h^2} f_1 + \frac{(x - x_0)(x-x_0-h)}{2h^2} f_2 \\ \space \\
y \space f'(x) \approx P'(x)
$$

Derivemos P(x)

$$
    P'(x) = \frac{f_0}{2h^2} [(x - x_1) + (x - x_1 - h)]
    - \frac{f_1}{h^2} [(x - x_0) + (x - x_0 - 2h)]
    + \frac{f_2}{2h^2} [(x - x_0) + (x - x_0 - h)] \\ \space \\
    \therefore f'(x_0) \approx P'(x_0) \\ \space \\ 
    \boxed{f'(x_0) \approx \frac 1{2h} [-3f_0 + 4f_1 - f_2]}
$$

Ahora obtengamos la aproximacion para $f'(x_1)$
$$
    f'(x_1) \approx P'(x_1) = \frac{f_0}{2h^2}[-h] - \frac{f_1}{h^2} [0] + \frac{f_2}{2h^2}[h] \\ \space \\
    = -\frac{f_0}{2h} + \frac{f_2}{2h} \\ \space \\
    \therefore \boxed{f'(x_1) \approx \frac 1{2h} [-f_0 + f_2]}
$$

Finalmente obtengamos la aprox. a $f'(x_2)$

$$
    f'(x_2) \approx P'(x_2) = \frac{f_0}{2h^2} [h] - \frac{f_1}{h^2}[2h] + \frac{f_2}{2h^2}[3h] \\ \space \\
    \boxed{f'(x_2) \approx \frac 1{2h} [f_0 - 4 f_1 + 3f_2]}
$$

Cota del error:
$$
    f(x) = P(x) + \frac{(x - x_0) (x - x_1) (x - x_2)} {3!} f'''(\xi(x)) \\ \space \\ 
    f'(x) = P(x) + D_x[\frac{(x-x_0)(x-x_1)(x-x_2)}{6} f'''(\xi (x))] \\ \space \\ 
    \therefore \text{El error para f'(x) es:} \\ \space \\
    Error = \frac 16 [(x-x_0)(x-x_1)(x-x_2) f^{(IV)}(\xi(x)) + f'''(\xi(x)) D_x\{(x-x_0)(x-x_1)(x-x_2)\}]
$$

Calculemos

$$
    D_x[(x-x_0)(x-x_1)(x-x_2)] = (x-x_0) \cdot D_x [(x-x_1)(x-x_2)] + (x-x_1)(x-x_2) \\ \space \\
    = (x - x_0)[(x-x_1) + (x-x_2)] + (x-x_1)(x-x_2) \\ \space \\
$$

Error para la formula de $x_0$
$$
    Error(x_0) = \frac 16 [0 + (-h)(-2h)]f'''(\xi(x)) \\ \space \\
    \boxed{Error(x_0) = \frac{h^2}3 f'''(\xi(x))}
$$

Error para la formula de $x_1$
$$
    Error(x_1) = \frac 16 [0 - h^2] f'''(\xi(x)) \\ \space \\
    \boxed{Error(x_1) = -\frac{h^2}6 f'''(\xi(x))}
$$

Error para la formula de $x_2$
$$
    Error(x_2) = \frac 16 [0 + 2h^2]f'''(\xi(x)) \\ \space \\ 
    \boxed{Error(x_2) = \frac {h^2}3 f'''(\xi(x))}
$$

Ejemplo:

Considerando 
$$
    f(x) = \frac{x^2 \cdot \sin(x+3)}{1 + e^{3x}}
$$

| i | $x_i$ | $f_i$ |
| --- | --- | --- | 
| 0 | 1.0 | 2 |
| 1 | 1.2 | 2 |
| 2 | 1.4 | 2 | 
| 3 | 1.6 | 2 |
| 4 | 1.8 | 2 |
| 5 | 2.0 | 2 | 

Obtenga las aproximaciones a $f'(x)$, aplicando la formula que de la mejor aproximacion

## Formula de 5 puntos
$(x_0, f_0), (x_1, f_1), (x_2, f_2), (x_3, f_3), (x_4, f_4)$
$$
\begin{aligned}
P(x) = & \ \frac{(x - x_1)(x - x_2)(x - x_3)(x - x_4)}{(x_0 - x_1)(x_0 - x_2)(x_0 - x_3)(x_0 - x_4)} f(x_0) \\
& + \frac{(x - x_0)(x - x_2)(x - x_3)(x - x_4)}{(x_1 - x_0)(x_1 - x_2)(x_1 - x_3)(x_1 - x_4)} f(x_1) \\
& + \frac{(x - x_0)(x - x_1)(x - x_3)(x - x_4)}{(x_2 - x_0)(x_2 - x_1)(x_2 - x_3)(x_2 - x_4)} f(x_2) \\
& + \frac{(x - x_0)(x - x_1)(x - x_2)(x - x_4)}{(x_3 - x_0)(x_3 - x_1)(x_3 - x_2)(x_3 - x_4)} f(x_3) \\
& + \frac{(x - x_0)(x - x_1)(x - x_2)(x - x_3)}{(x_4 - x_0)(x_4 - x_1)(x_4 - x_2)(x_4 - x_3)} f(x_4)
\end{aligned}
$$
Considerando $h = x_i - x_{i-1}$
$$
    P(x) = \frac{f_0}{24h^4} \prod ^ 4 _ {i = 1}(x - x_i) - \frac{f_1}{6h^4} \prod^4_{i = 0, i \ne 1}(x-x_i) + \frac{f_2}{4h^4} \prod ^4_{i = 0, i \ne 2} (x-x_i) - \frac{f_3}{6h^4} \prod^4_{i=0, i \ne 3}(x-x_i) + \frac{f_4}{24h^4} \prod^3_{i=0}(x-x_i)
$$

$$
    \begin{aligned}
    \Rightarrow P'(x) = &\frac{f_0}{24h^4} \left[ \begin{aligned} &(x-x_1)(x-x_2)\{(x-x_3) + (x-x_4)\} + \\ &(x-x_3)(x-x_4)\{(x-x_1) + (x-x_2)\} \end{aligned} \right] \\[1ex]
    &- \frac{f_1}{6h^4} \left[ \begin{aligned} &(x-x_0)(x-x_2)\{(x-x_3) + (x-x_4)\} + \\ &(x-x_3)(x-x_4)\{(x-x_0) + (x-x_2)\} \end{aligned} \right] \\[1ex]
    &+ \frac{f_2}{4h^4} \left[ \begin{aligned} &(x-x_0)(x-x_1)\{(x-x_3) + (x-x_4)\} + \\ &(x-x_3)(x-x_4)\{(x-x_0) + (x-x_1)\} \end{aligned} \right] \\[1ex]
    &- \frac{f_3}{6h^4} \left[ \begin{aligned} &(x-x_0)(x-x_1)\{(x-x_2) + (x-x_4)\} + \\ &(x-x_2)(x-x_4)\{(x-x_0) + (x-x_1)\} \end{aligned} \right] \\[1ex]
    &+ \frac{f_4}{24h^4} \left[ \begin{aligned} &(x-x_0)(x-x_1)\{(x-x_2) + (x-x_3)\} + \\ &(x-x_2)(x-x_3)\{(x-x_0) + (x-x_1)\} \end{aligned} \right]
    \end{aligned}    
$$

$$
    \therefore \\ 
    \begin{aligned}
    f'(x_0) \approx P'(x_0) = \frac{f_0}{24h^4}[\overbrace{(-h)(-2h)\{-3h-4h\}}^{-14h^3} + \overbrace{(-3h)(-4h)\{-h-2h\}}^{-36h^3}] \\ 
        - \frac{f_1}{6h^4}[\overbrace{(-3h)(-4h)\{-2h\}} ^ {-24h^3}] \\ 
        + \frac{f_2}{4h^4}[\overbrace{(-3h)(-4h)\{-h\}}^{-12h^3}] \\ 
        - \frac{f_3}{6h^4}[\overbrace{(-2h)(-4h)\{-h\}}^{-8h^3}] \\ 
        + \frac{f_2}{24h^4}[\overbrace{(-2h)(-3h)\{-h\}}^{-6h^3}] \\ 
    \end{aligned} \\ \space \\ 
    \therefore \\ 
    f'(x_0) \approx - \frac{50 f_0}{24h} + \frac{24_f1}{6h} - \frac{12f_2}{4h} + \frac{8f_3}{6h} - \frac{6f_4}{24h} \\ \space \\ 
    f'(x_0) \approx \frac{-25f_0}{12h} + \frac{4f_1}{h} - \frac{3f_2}h + \frac{4f_3}{3h} - \frac{f_4}{4h} \\ \space \\ 
    \boxed{f'(x_0) \approx \frac1{12h}[-25f_0 + 48f_1 - 36 f_2 + 16f_3 - 3f_4]} \\ \space \\ 
    \boxed{f'(x_4) \approx \frac1{12h}[25f_4 - 48f_3 + 36 f_2 - 16f_1 + 3f_0]}
$$
Ahora
$$
    f'(x_1) \approx  \\ 
    \begin{aligned}
    P'(x_1) = 
    \frac{f_0}{24h^4}[0 + \overbrace{(-2h)(-3h)\{0 - h\}}^{-6h^3}] \\ 
    - \frac{f_1}{6h^4}[\overbrace{(h)(-h)\{-2h-3h\}}^{5h^3} + \overbrace{(-2h)(-3h)\{h - h\}}^0] \\ 
    + \frac{f_2}{4h^4}[0 + \overbrace{(-2h)(-3h)\{h + 0\}}^{6h^3}] \\
    - \frac{f_3}{6h^4}[0 + \overbrace{(-h)(-3h)\{h + 0\}}^{3h^3}] \\
    + \frac{f_4}{24h^4}[0 + \overbrace{(-h)(-2h)\{h + 0\}}^{2h^3}]
    \end{aligned}
    \\ \space \\
    f'(x_1) \approx \frac{-6f_0}{24h} - \frac{5f_1}{6h} + \frac{6f_2}{4h} - \frac{3f_3}{6h} + \frac{2f_4}{24h} \\ \space \\ 
    = - \frac{f_0}{4h} - \frac{5f_1}{6h} + \frac{3f_2}{2h} - \frac{f_3}{2h} + \frac{f_4}{12h} \\ \space \\ 
    \boxed{f'(x_1)\approx \frac 1{12h} [-3f_0 - 10f_1 + 18f_2 - 6f_3 + f_4]} \\ \space \\ 
    \boxed{f'(x_3)\approx \frac 1{12h} [3f_4 + 10f_3 - 18f_2 + 6f_1 - f_0]}
$$

Finalmente 
$$
    f'(x_2) \approx \\ 
    \begin{aligned}
        P'(x_2) 
        = \frac{f_0}{24h^4}[0 + \overbrace{(-h)(-2h)\{h + 0\}}^{2h^3}] \\ 
        - \frac{f_1}{6h^4}[0 + \overbrace{(-h)(-2h)\{2h + 0\}}^{4h^3}] \\ 
        + \frac{f_2}{4h^4}[\overbrace{(h)(-h)\{-h-2h\}}^{-6h^3} + \overbrace{(-h)(-2h)\{2h + h\}}^{6h^3}] \\ 
        - \frac{f_3}{6h^4}[\overbrace{(2h)(h)\{0 - 2h\}}^{-4h^3} + 0] \\ 
        + \frac{f_4}{24h^4}[\overbrace{(2h)(h)\{0 - h\}}^{-2h^3} + 0] \\ 
    \end{aligned}
    \\ \space \\ 
    f'(x_2) \approx \frac{f_0}{12h} - \frac{2f_1}{3h} \frac{2f_3}{3h} - \frac{f_4}{12h} \\ \space \\ 
    \boxed{f'(x_2) \approx \frac 1{12h}[f_0 - 8f_1 + 8f_3 - f_4]}
$$

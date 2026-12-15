def simpson13_comp(f, a, b, k):
    h = (b-a)/(2*k)
    x0 = a
    xn = b
    s_pares = 0
    s_impares = 0

    for i in range(1, k):
        x_par = a + 2 * h * i
        s_pares += f(x_par)
    for i in range(1, k+1):
        x_impar = a + h * (2 * i - 1)
        s_impares += f(x_impar)
    return (h/3) * (f(x0) + 2 * s_pares + 4 * s_impares + f(xn))


def cuad_adap(f,a,b,e,i=1, n=1):
    s1h, s2h = simpson13_comp(f, a, (a+b)/2, n), simpson13_comp(f, (a+b)/2, b, n)
    err = abs(s1h + s2h - simpson13_comp(f, a,b, n))

    if err > 15*e:
        return cuad_adap(f, a, (a+b)/2,  e/2, i=i+1) + cuad_adap(f, (a+b)/2, b, e/2, i=i+1)
    else:
        print(f'Intervalo: {a} - {b}; Para la iteracion {i}')
        return s1h + s2h
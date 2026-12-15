import numpy as np
import pandas as pd

def runge_kutta(f, alpha,a, b, n):
    w = [alpha]
    h = (b-a)/n
    for i in range(20):
        ti = a + i * h
        wi = w[-1]
        ki = f(ti, wi)
        w.append(wi + h * f(ti + (h/2), wi + (h/2) * ki))
    return w
def runge_kutta_4(f, alpha, a, b, n):
    w = [alpha]
    h = (b-a) / n
    for i in range(n):
        ti = a + i * h
        wi = w[-1]
        k1 = h * f (ti,wi)
        k2 = h * f(ti + 0.5*h, wi + 0.5 * k1)
        k3 = h * f(ti + 0.5*h, wi + 0.5 * k2)
        k4 = h * f(ti + h, wi + k3)
        w.append(wi + (1/6) * (k1 + 2 * k2 + 2 * k3 + k4))
    return w

if __name__ == "__main__":
    f = lambda t,y: -5 * y + 3 * t * y
    df = lambda t,y: -5 * f(t,y) + 3 * t * f(t,y) + 3 * y
    ddf = lambda t,y: -5 * df(t,y) + 3 * t * df(t,y) + 6 * f(t,y)
    alpha = 2
    a = 0
    b = 2
    n = 20
    h = (b-a)/n

    sol = runge_kutta(f,alpha,a,b,n)
    sol_cy = runge_kutta_4(f,alpha,a,b,n)
    sol_exacta = [2 * np.exp(-5 * t + (3/2) * t**2) for t in np.linspace(a,b,n+1)]
    sol_euler = [alpha]
    sol_taylor2 = [alpha]
    sol_taylor3 = [alpha]

    t = np.linspace(a,b, n+1)
    for ti in t[:-1]:
        w_eul = sol_euler[-1]
        w_tay2 = sol_taylor2[-1]
        w_tay3 = sol_taylor3[-1]
        w_eu = sol_euler[-1]
        sol_euler.append(w_eu + h * f(ti, w_eu))

        w_t2 = sol_taylor2[-1]
        sol_taylor2.append(w_t2 + h * f(ti, w_t2) + (h ** 2 / 2) * df(ti, w_t2))

        w_t3 = sol_taylor3[-1]
        sol_taylor3.append(
            w_t3 + h * f(ti, w_t3) + (h ** 2 / 2) * df(ti, w_t3) + (h ** 3 / 6) * ddf(ti, w_t3)
        )


    df = pd.DataFrame({
        't': t,
        'sol-exacta': sol_exacta,
        'Runge-kutta-2': sol,
        'Runge-kutta-4': sol_cy,
        'euler': sol_euler,
        'Taylor2': sol_taylor2,
        'Taylor3':sol_taylor3
    })

    print(df)

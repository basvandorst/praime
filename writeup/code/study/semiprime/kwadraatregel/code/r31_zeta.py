"""Riemann–Siegel Z(t), theta(t), nulpunten van zeta op de kritieke lijn en Gram-punten; zuivere Python.
Hulpmodule voor ronde 31 (vormen 01, 02, 04)."""
import math, cmath
TWOPI = 2 * math.pi
def theta(t):
    """Riemann–Siegel theta: asymptotische reeks (nauwkeurig voor t > ~10)."""
    return t / 2 * math.log(t / TWOPI) - t / 2 - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)
def Psi(p): return math.cos(TWOPI * (p * p - p - 1 / 16)) / math.cos(TWOPI * p)
def Psi3(p, h=5e-3): return (Psi(p + 2 * h) - 2 * Psi(p + h) + 2 * Psi(p - h) - Psi(p - 2 * h)) / (2 * h ** 3)
def Z_rs(t):
    """Hardy-functie Z(t) = e^{i theta} zeta(1/2+it) via Riemann–Siegel: hoofdsom 2 sum cos(theta - t ln n)/sqrt n
    over n <= sqrt(t/2pi), plus resttermen C0 en C1 (Edwards, hfst. 7)."""
    a = math.sqrt(t / TWOPI); N = int(a); p = a - N; th = theta(t)
    s = sum(math.cos(th - t * math.log(n)) / math.sqrt(n) for n in range(1, N + 1))
    return 2 * s + (-1) ** (N - 1) * a ** -0.5 * (Psi(p) - Psi3(p) / (96 * math.pi ** 2) / a)
B2K = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6]
def zeta_em(s, M=25, K=7):
    """zeta(s) via Euler–Maclaurin (exact tot ~1e-10 voor |Im s| < ~2 pi M / 1.5)."""
    tot = sum(n ** (-s) for n in range(1, M)) + M ** (1 - s) / (s - 1) + M ** (-s) / 2
    for k in range(1, K + 1):
        prod = 1
        for j in range(2 * k - 1): prod *= (s + j)
        tot += B2K[k - 1] / math.factorial(2 * k) * prod * M ** (-s - 2 * k + 1)
    return tot
def Z_em(t): return (cmath.exp(1j * theta(t)) * zeta_em(0.5 + 1j * t)).real
def Z(t):
    """Z(t): Euler–Maclaurin voor t < 60 (daar is de RS-reeks met 1-3 termen te grof), anders Riemann–Siegel."""
    return Z_em(t) if t < 60 else Z_rs(t)
def nulpunten(tmax=240.0, stap=0.02, t0=10.0):
    """Nulpunten van Z op (t0, tmax) via tekenwissel en bisectie (Z heeft daar alleen enkelvoudige nulpunten)."""
    uit = []; t = t0; z = Z(t)
    while t < tmax:
        t2 = t + stap; z2 = Z(t2)
        if z * z2 < 0:
            a, b, fa = t, t2, z
            for _ in range(40):
                m = (a + b) / 2; fm = Z(m)
                if fa * fm <= 0: b = m
                else: a, fa = m, fm
            uit.append((a + b) / 2)
        t, z = t2, z2
    return uit
def gram(nmax, g0=17.0):
    """Gram-punten g_n (n = 0..nmax) met theta(g_n) = n*pi, via Newton."""
    out = []; g = g0
    for n in range(0, nmax + 1):
        for _ in range(30):
            d = (theta(g) - n * math.pi) / (0.5 * math.log(g / TWOPI)); g -= d
            if abs(d) < 1e-12: break
        out.append(g); g += TWOPI / math.log(g / TWOPI)
    return out
def N_glad(T):
    """Riemann–von Mangoldt hoofdterm: N(T) ≈ theta(T)/pi + 1."""
    return theta(T) / math.pi + 1
if __name__ == '__main__':
    import time; t = time.time(); g = nulpunten()
    print(len(g), g[:5], 'tijd', round(time.time() - t, 2))
    print('N_glad(240)=', N_glad(240)); print('gram', gram(5))

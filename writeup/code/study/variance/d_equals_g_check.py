# Idea 1: D(delta) = A(delta) - (2/delta) G(1+delta);  G(y) = S(y) - y ln y + (1+gamma) y, S(y) = sum_{n<=y} Lambda(n)(y/n - 1).
# Check (i) the algebra against the stored closed form, (ii) the limit sum 1/|rho|^2, (iii) the zero side:
#   delta*D(delta) = sum_rho |y^rho - 1|^2/|rho|^2 (RH)  and  G(y) = ln 2pi - sum_rho y^rho/(rho(rho-1)),
# so with rho = 1/2 + i g:  delta*D = (y+1) Sigma - 2 sqrt(y) sum cos(g ln y)/|rho|^2,  Sigma = sum 1/|rho|^2.
import numpy as np, math
from sympy import primerange
gam = 0.5772156649015329
g = np.loadtxt('/home/bas/praime/writeup/data/riemann/zeros_40000_flint.txt'); g = g if g.ndim == 1 else g[:, -1]
Sigma = 2 + gam - math.log(4*math.pi)          # sum over all zeros of 1/|rho|^2 (both signs)
pp = []
for p in primerange(2, 200):
    q = p
    while q < 200: pp.append((q, math.log(p))); q *= p
def S(y): return sum(l*(y/n - 1) for n, l in pp if n <= y)
def G(y): return S(y) - y*math.log(y) + (1+gam)*y
def D_closed(d):
    y = 1+d
    return math.log(1/d) - gam - math.log(2*math.pi) + 2*math.log(y) + ((2+d)/d)*math.log(1+d/2) - (2/d)*S(y)
def A(d):
    y = 1+d
    return math.log(1/d) - gam - math.log(2*math.pi) + 2*math.log(y) + ((2+d)/d)*math.log(1+d/2) - (2/d)*(y*math.log(y) - (1+gam)*y)
w = 1/(0.25 + g*g)
def zero_cos(y):   # sum over all zeros (both signs) of cos(g ln y)/|rho|^2, truncated at 40,000 (tail ~ 1e-5)
    return 2*np.sum(w*np.cos(g*math.log(y)))
print("Sigma closed %.6f, from 40000 zeros %.6f" % (Sigma, 2*w.sum()))
print(" y     D_closed   A-(2/d)G   zeros:[(y+1)Sig-2sqrt(y)C]/d    G(y) primes   G(y) zeros")
for y in (1.5, 2, 3, 4, 5, 7, 10, 20, 50, 100, 150):
    d = y-1; C = zero_cos(y)
    Dz = ((y+1)*Sigma - 2*math.sqrt(y)*C)/d
    # G from zeros: ln 2pi - sum y^rho/(rho(rho-1)); on the line rho(rho-1) = -|rho|^2 -> + sqrt(y) * sum cos(g ln y)/|rho|^2 (plus O(y^-2))
    Gz = math.log(2*math.pi) + math.sqrt(y)*C
    print("%5.1f  %9.6f  %9.6f  %9.6f                   %9.5f   %9.5f" % (y, D_closed(d), A(d) - 2*G(y)/d, Dz, G(y), Gz))

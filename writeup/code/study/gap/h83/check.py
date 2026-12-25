import sympy as sp, math
from mpmath import mp, zeta, pi, mpf
mp.dps = 20
# (2) direction-sum calculus, general d
d, r, K, mu, t = sp.symbols('d r K mu t', positive=True)
t_of_mu = r**((d-1)/(d+1)) * K**(-1/(d+1)) * mu**(-2/(d+1))
check_mu = sp.simplify(r**((d-1)/2) * t_of_mu**(-(d+1)/2) * K**(-sp.Rational(1,2)) / mu)
print("mu(t(mu))/mu =", check_mu)
expr = sp.simplify(t_of_mu**(d-1) * sp.diff(t_of_mu, mu) * (-1))
target = sp.Rational(2,1)/(d+1) * r**(d*(d-1)/(d+1)) * K**(-d/(d+1)) * mu**(-(3*d+1)/(d+1))
print("t^(d-1)|dt/dmu| / target =", sp.simplify(expr/target))
# constants
I = mpf('2.7125216978'); J3 = mpf('1.1779')
print("C_2 = 2I/pi^2 =", 2*I/pi**2, " 4J_2/pi^2 with J_2=I/2:", 4*(I/2)/pi**2, " 4I/pi =", 4*I/pi)
print("C_3 = J/(2 zeta3) =", J3/(2*zeta(3)), " 2J/(4 zeta3) =", 2*J3/(4*zeta(3)))
print("C_4 factor 2/(5 zeta4) =", 2/(5*zeta(4)), " 36/pi^4 =", 36/pi**4, " 5zeta4/2 =", 5*zeta(4)/2)
# (8) normalisations
for dd in (2,3,4):
    S = 2*pi**(mpf(dd)/2)/mp.gamma(mpf(dd)/2)
    print("d=%d |S^{d-1}| = %s" % (dd, S))
print("4pi*0.4894*1000^1.5 =", 4*pi*mpf('0.4894')*mpf(1000)**1.5)
f3 = {12:4408, 18:15400, 27:31304, 40:74184}
for R,f in f3.items():
    print("r=%d f3=%d C4=%.4f" % (R, f, f/(2*math.pi**2*R**2.4)))
# exponent over 12,18,27,40
import numpy as np
xs = np.log(list(f3.keys())); ys = np.log(list(f3.values()))
print("fitted exponent", np.polyfit(xs, ys, 1)[0])
# rho_d: inscribed regular simplex volume and threshold
for dd in (3,4,5):
    n = dd-1
    vol_coef = dd**(dd/2)/(math.factorial(n)*n**(n/2))  # volume = coef * rho^n
    rho = (n**(n/2)/dd**(dd/2))**(1/n)
    kappa = math.pi**(n/2)/math.gamma(n/2+1)
    print("d=%d simplex coef %.5f (d=3: 3sqrt3/4=%.5f) rho_d=%.5f ball vol=%.4f" % (dd, vol_coef, 3*math.sqrt(3)/4, rho, kappa*rho**n))
# j* exponent: rho_j = sqrt(2(j+phi)) mu^(1/(d-1)); j* for rho_cov
for dd in (3,4,6):
    n = dd-1; m = 0.01; rc = 1.0
    jstar_true = rc**2/(2*m**(2/n))
    jstar_note = rc**n/((math.pi**(n/2)/math.gamma(n/2+1))*2**(n/2)*m)
    print("d=%d mu=%.2f j* true %.1f  note formula %.1f" % (dd, m, jstar_true, jstar_note))

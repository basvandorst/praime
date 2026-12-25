from mpmath import mp, mpf, quad, sqrt, pi, pslq, cbrt, log, gamma, zeta, catalan, euler, atan, asinh
mp.dps = 32
def P_e(e):
    return quad(lambda d: (sqrt(1+e*d)-1)*(1-sqrt(1-e*(1-d))), [0,1])
I8 = mpf(8)**(mpf(2)/3)*quad(lambda e: e**(-mpf(5)/3)*P_e(e), [0,1])
I02 = mpf(3)/2*mpf(2)**(mpf(2)/3) - mpf(3)/20*mpf(2)**(mpf(5)/3)
I08 = mpf('2.58376502408928010693390713969')
I28 = I08 - I02
Itot = I08 + I8
G = lambda m: quad(lambda t: (1-sqrt(t))*(sqrt(t+m)-1), [0,1])
Dpiece = mpf(8)**(mpf(2)/3)*quad(lambda m: m**(-mpf(8)/3)*G(m), [1, mp.inf])
print("I8", I8); print("I28", I28); print("I", Itot); print("Dpiece", Dpiece, "h73 0.4289183794325783")
c2 = cbrt(2); c4 = c2**2; s3 = sqrt(3); s2 = sqrt(2)
g13 = gamma(mpf(1)/3); g23 = gamma(mpf(2)/3)
names = ['1','2^(1/3)','2^(2/3)','sqrt2','sqrt3','pi','pi*sqrt3','pi*2^(1/3)','pi*2^(2/3)','ln2','ln3','ln2*2^(1/3)','ln2*2^(2/3)','ln(1+sqrt2)','asinh(1)*2^(1/3)','asinh(1)*2^(2/3)','G13^3/pi','G23^3','sqrt3*2^(1/3)','sqrt3*2^(2/3)','sqrt2*2^(1/3)','sqrt2*2^(2/3)','pi*sqrt3*2^(1/3)','pi*sqrt3*2^(2/3)']
vals = [mpf(1),c2,c4,s2,s3,pi,pi*s3,pi*c2,pi*c4,log(2),log(3),log(2)*c2,log(2)*c4,log(1+s2),asinh(1)*c2,asinh(1)*c4,g13**3/pi,g23**3,s3*c2,s3*c4,s2*c2,s2*c4,pi*s3*c2,pi*s3*c4]
for label, x in [("I8",I8),("I28",I28),("I",Itot),("Dpiece",Dpiece)]:
    r = pslq([x]+vals, maxcoeff=2000, maxsteps=10**6, tol=mpf(10)**-26)
    print(label, r)
    if r:
        print("  ", [(n,c) for n,c in zip(['x']+names, r) if c])

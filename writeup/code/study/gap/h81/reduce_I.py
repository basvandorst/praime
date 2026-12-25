from mpmath import mp, mpf, quad, sqrt, pi, identify, pslq, cbrt, log, atan, zeta, gamma
mp.dps = 30
# tail piece: I_8 = int_8^inf lam^(-1/3) P(lam) dlam, with e = 8/lam
def P_e(e):
    return quad(lambda d: (sqrt(1+e*d)-1)*(1-sqrt(1-e*(1-d))), [0,1])
I8a = mpf(8)**(mpf(2)/3)*quad(lambda e: e**(-mpf(5)/3)*P_e(e), [0,1])
# other order
I8b = mpf(8)**(mpf(2)/3)*quad(lambda d: quad(lambda e: e**(-mpf(5)/3)*(sqrt(1+e*d)-1)*(1-sqrt(1-e*(1-d))), [0,1]), [0,1])
print("I8", I8a, I8b)
# head [0,8] from h73: P_edge(lam,phi)
def P_lam(lam):
    lam = mpf(lam)
    # phi >= lam/8: line 0 first, W0 = 2 sqrt(2 phi/lam): P = min(W0-1,1)
    a = lam/8
    if a < 1:
        f = lambda ph: min(2*sqrt(2*ph/lam)-1, 1)
        pts = [a, 1]
        b = lam/2  # W0=2 at phi=lam/2
        if a < b < 1: pts = [a, b, 1]
        head = quad(f, pts)
    else:
        head = mpf(0)
    # phi < lam/8: (1-W0)(min(W1-1,1)), W0 = 2 sqrt(2 phi/lam), W1 = 2 sqrt(2(1+phi)/lam); phi = lam t/8
    g = lambda t: (1-sqrt(t))*min(sqrt(t+8/lam)-1, 1)
    tk = 4 - 8/lam  # W1 = 2
    pts = [0,1]
    if 0 < tk < 1: pts = [0, tk, 1]
    return head + (min(a,1))*quad(g, [p*1 for p in pts]) if a<1 else head + quad(lambda ph: (1-2*sqrt(2*ph/lam))*min(2*sqrt(2*(1+ph)/lam)-1,1), [0,1])
for lam in [1, 2, 3, 5, 8]:
    print(lam, P_lam(lam))
# I_[0,8] with substitution lam = u^6 (lam^(-1/3) dlam = 6 u^3 du)
I08 = quad(lambda u: 6*u**3*P_lam(u**6), [0, mpf(2)**(mpf(1)/6), (mpf(8)/3)**(mpf(1)/6), mpf(4)**(mpf(1)/6), mpf(8)**(mpf(1)/6)])
print("I08", I08, "h73 B = 2.58376502408928011")
I = I08 + I8a
print("I", I, "h76: 2.7125216975 +- 4e-10")

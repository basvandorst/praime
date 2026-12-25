import mpmath as mp
mp.mp.dps = 25
SQ2 = mp.sqrt(2)
def G(mu):
    J = (2+mu)/4*mp.sqrt(1+mu) - mu**2/8*mp.log(2+mu+2*mp.sqrt(1+mu)) + (mu**2/8)*mp.log(mu)
    return mp.mpf(2)/3*((1+mu)**1.5 - mu**1.5) - mp.mpf(1)/3 - J
def ebar(l):
    if l <= 8: return (4*SQ2/3)*l**-0.5 - 1 + l/24 + (l/8)*G(8/l)
    e = 8/l; sp, sm = mp.sqrt(1+e), mp.sqrt(1-e)
    return (sp-sm)/(6*e) + 5*(sp+sm)/12 - 1 + (e/4)*mp.log((1+sp)/(1+sm))
f = lambda u: 6*u**3*ebar(u**6)   # lam = u^6: lam^(-1/3) dlam = u^-2 6u^5 du
A = mp.quad(f, [0, 2**(mp.mpf(1)/6), (mp.mpf(8)/3)**(mp.mpf(1)/6), 4**(mp.mpf(1)/6), 8**(mp.mpf(1)/6)])
L = mp.mpf(4096); T = mp.quad(f, [8**(mp.mpf(1)/6), 64**(mp.mpf(1)/6), 512**(mp.mpf(1)/6), L**(mp.mpf(1)/6)])
tail = 2*L**(-mp.mpf(4)/3) + mp.mpf(16)/5*L**(-mp.mpf(10)/3)
print('A[0,8] =', A, ' (h73: 11.22891837943257834)')
print('I_B =', A + T + tail)

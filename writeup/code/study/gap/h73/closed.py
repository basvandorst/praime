import mpmath as mp
mp.mp.dps = 30
# A(0,8) = 10.8 + 8^(2/3) * int_1^inf mu^(-8/3) G(mu) dmu, G(mu) = int_0^1 (1-sqrt t)(sqrt(t+mu)-1) dt   (derived: phi = lam t/8)
G = lambda mu: mp.quad(lambda t: (1-mp.sqrt(t))*(mp.sqrt(t+mu)-1), [0, 1])
S = mp.mpf(8)**(mp.mpf(2)/3)*mp.quad(lambda mu: mu**(-mp.mpf(8)/3)*G(mu), [1, 4, 16, mp.inf])
A = mp.mpf('10.8') + S
print("S-part =", S, " A(0,8) =", A)
# closed form attempt: swap order: int_0^1 (1-sqrt t) H(t) dt - (1/3) * (3/5),  H(t) = int_1^inf mu^(-8/3) sqrt(mu+t) dmu
H = lambda t: mp.quad(lambda mu: mu**(-mp.mpf(8)/3)*mp.sqrt(mu+t), [1, mp.inf])
S2 = mp.mpf(8)**(mp.mpf(2)/3)*(mp.quad(lambda t: (1-mp.sqrt(t))*H(t), [0, 1]) - mp.mpf(1)/5)
print("S-part (swapped) =", S2)
for c in [['pi','sqrt(3)','log(2)','log(3)'], ['pi','sqrt(3)','2**(1/3)','2**(2/3)'], ['pi','sqrt(3)','2**(1/3)','log(2)','log(3)'], ['pi*sqrt(3)','log(2)','log(3)','2**(1/3)','2**(2/3)']]:
    print(c, mp.identify(S, c))
# the lambda > 8 part: I - B(0,8) (depends on the numeric I): record

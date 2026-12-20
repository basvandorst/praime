"""Idee 4: puzzel-zetafunctie Z(s) = sum_{p<q} ((p+q)/2) (pq)^(-2s) = 1/2 [P(2s-1)P(2s) - P(4s-1)], P = priemzeta.
Numerieke toets en gemiddelde orde van f over alle rijen."""
import math, sys, time
from array import array
from itertools import accumulate
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import zeef

t0 = time.time()
Y = 4_000_000
s = zeef(Y)
P = [i for i in range(3, Y+1) if s[i]]          # oneven priemgetallen
print(f"{len(P)} oneven priemgetallen tot {Y} ({time.time()-t0:.1f}s)")

def zeta(x, N=20000):
    """Riemann-zeta voor reële x>1 via Euler-Maclaurin."""
    S = sum(k**-x for k in range(1, N))
    S += N**(1-x)/(x-1) + 0.5*N**-x + x*N**(-x-1)/12 - x*(x+1)*(x+2)*N**(-x-3)/720
    return S
def mu_list(K):
    mu = [1]*(K+1); isp = [True]*(K+1)
    for i in range(2, K+1):
        if isp[i]:
            for j in range(i, K+1, i):
                if j > i: isp[j] = False
                mu[j] = -mu[j]
            for j in range(i*i, K+1, i*i): mu[j] = 0
    return mu
MU = mu_list(200)
def priemzeta(x):
    """P(x) = sum_k mu(k)/k ln zeta(kx), alle priemgetallen (ook 2)."""
    return sum(MU[k]/k * math.log(zeta(k*x)) for k in range(1, 200) if MU[k] and k*x < 60) + sum(MU[k]/k*2**(-k*x) for k in range(1,200) if MU[k] and k*x >= 60)
def priemzeta_oneven(x): return priemzeta(x) - 2**-x

def Z_formule(sv):
    return 0.5*(priemzeta_oneven(2*sv-1)*priemzeta_oneven(2*sv) - priemzeta_oneven(4*sv-1))
def Z_direct(sv):
    # sum over p<q, pq<=Y
    tot = 0.0
    for i, p in enumerate(P):
        if p*p > Y: break
        lim = Y // p
        # q in P[i+1:], q <= lim: gebruik bisectie
        import bisect
        j = bisect.bisect_right(P, lim)
        for q in P[i+1:j]:
            tot += 0.5*(p+q) * (p*q)**(-2*sv)
    return tot
print("Z(s) direct (pq<=Y) versus formule in priemzeta's (alleen oneven priemen):")
for sv in (1.25, 1.5, 2.0, 3.0):
    d, fo = Z_direct(sv), Z_formule(sv)
    # staart: ruwe bovengrens sum_{m>Y} (m/2) m^{-2s} * dichtheid semipriemen ~ ln ln Y/ln Y
    tail = 0.5 * Y**(2-2*sv)/(2*sv-2) * math.log(math.log(Y))/math.log(Y)
    print(f"  s={sv}: direct {d:.9f}, formule {fo:.9f}, verschil {fo-d:.2e} (staartschatting {tail:.1e}), relatief {abs(fo-d)/fo:.1e}")

# gemiddelde orde: S(y) = sum_{p<q, pq<=y} (p+q)/2  en aantal rijen R(y)
print("\nGemiddelde orde: S(y)=Σf over rijen met sqrt n<=y, voorspelling hoofdterm P_oneven(2)·y²/(2 ln y)")
P2 = priemzeta_oneven(2)
# prefix sommen van priemgetallen
import bisect
pref = array('q', [0]) * (len(P)+1)
for i, p in enumerate(P): pref[i+1] = pref[i] + p
for y in (10**4, 10**5, 10**6, 4*10**6):
    S = 0; R = 0; Sq = 0
    for i, p in enumerate(P):
        if p*p >= y: break
        j = bisect.bisect_right(P, y//p)
        cnt = j - (i+1)
        if cnt <= 0: continue
        sumq = pref[j] - pref[i+1]
        R += cnt; S += (p*cnt + sumq)       # 2f gesommeerd
        Sq += sumq
    S /= 2
    hoofd = P2 * y*y/(2*math.log(y))
    # verfijnd: sum_p (y/p)^2/(2 ln(y/p)) * (1 - correctie) -> gebruik li-achtige: sum_{q<=t} q ≈ t^2/(2 ln t) + t^2/(4 ln^2 t)
    verf = 0.5*sum((y/p)**2/(2*math.log(y/p)) + (y/p)**2/(4*math.log(y/p)**2) - (p*p/(2*math.log(p)) if p>2 else 0) for p in P if p*p < y)
    print(f"  y={y:>8d}: rijen {R:>8d}, S(y)={S:.4e}, gemiddelde f {S/R:.1f}, hoofdterm {hoofd:.4e} (ratio {S/hoofd:.3f}), verfijnd {verf:.4e} (ratio {S/verf:.3f}); f̄/y^(1/2)... f̄·ln y/y = {S/R*math.log(y)/y:.3f}")
print("\nNatuurlijke grens: P(x) is analytisch voor Re x>0 met natuurlijke grens Re x=0 (singulariteiten in 1/k en op de nulpunten van ζ(kx)); "
      "Z(s) via P(2s-1) heeft dus singulariteit in s=1 (ln-type) en natuurlijke grens Re s=1/2; Z(s) is NIET meromorf voortzetbaar tot het hele vlak.")
print(f"tijd {time.time()-t0:.1f}s")

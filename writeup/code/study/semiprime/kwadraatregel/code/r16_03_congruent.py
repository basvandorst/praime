"""Ronde 16, idee 3: zijn de puzzelwortels sqrt(n) = pq congruente getallen? (Tunnell-telling)"""
import sys, math, time
sys.path.insert(0, '.')
from r14_common import controle, rijen_pqfb, is_sq
t0 = time.time()

def tunnell(m):
    """A = #{2x^2+y^2+8z^2 = m}, B = #{2x^2+y^2+32z^2 = m}, (x,y,z) in Z^3, m oneven."""
    A = B = 0
    zmax = math.isqrt(m // 8)
    for z in range(-zmax, zmax + 1):
        r8 = m - 8*z*z
        xmax = math.isqrt(r8 // 2)
        for x in range(-xmax, xmax + 1):
            r = r8 - 2*x*x
            if is_sq(r):
                A += 1 if r == 0 else 2
        if z % 2 == 0:  # 32 z'^2 met z' = z/2
            pass
    zmax = math.isqrt(m // 32)
    for z in range(-zmax, zmax + 1):
        r8 = m - 32*z*z
        xmax = math.isqrt(r8 // 2)
        for x in range(-xmax, xmax + 1):
            r = r8 - 2*x*x
            if is_sq(r):
                B += 1 if r == 0 else 2
    return A, B

def congruent(m):
    A, B = tunnell(m)
    return A == 2*B, A, B

def driehoek(m, lim=200):
    """Zoek rationale rechthoekige driehoek met oppervlakte m: benen (u^2-v^2)/k, 2uv/k, opp = uv(u^2-v^2)/k^2."""
    for k in range(1, lim+1):
        doel = m * k * k
        for v in range(1, lim):
            for u in range(v+1, lim+1):
                a = u*v*(u*u - v*v)
                if a == doel:
                    from fractions import Fraction as Fr
                    return Fr(u*u - v*v, k), Fr(2*u*v, k), Fr(u*u + v*v, k)
                if a > doel: break
    return None

out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

pr("Tunnell: m congruent  =>  A(m) = 2 B(m); omkering onder BSD. m oneven, kwadraatvrij.")
pr("")
pr("Zeven rijen + gat 35:")
pr(f"{'m':>5} {'p':>3} {'q':>3} {'f':>3} {'b':>3} {'m%8':>4} {'A':>4} {'B':>4} congr  driehoek (benen, hyp)")
rij = rijen_pqfb() + [(1225, 5, 7, 6, 1)]
cong_rijen = []
for n, p, q, f, b in rij:
    m = p*q
    c, A, B = congruent(m)
    d = driehoek(m, 120) if c else None
    ds = f"{d[0]}, {d[1]}, {d[2]}" if d else ("-" if not c else "niet gevonden (u,v,k<=120)")
    pr(f"{m:>5} {p:>3} {q:>3} {f:>3} {b:>3} {m%8:>4} {A:>4} {B:>4} {'ja ' if c else 'nee'}    {ds}")
    cong_rijen.append(c)
pr(f"Rijen 1-7 congruent: {sum(cong_rijen[:7])}/7; gat 35: {'congruent' if cong_rijen[7] else 'NIET congruent'}")
pr("")

# Controles
ctr = controle(50)
res = []
for n, p, q, f, b in ctr:
    m = p*q
    c, A, B = congruent(m)
    res.append((m, p, q, f, b, c, A, B))
nc = sum(r[5] for r in res)
pr(f"91 controles (3 <= p < q < 50): congruent {nc}/91 = {nc/91:.3f}")
pr("")
pr("Per m mod 8:")
for r8 in (1, 3, 5, 7):
    sub = [r for r in res if r[0] % 8 == r8]
    k = sum(r[5] for r in sub)
    pr(f"  m = {r8} mod 8: {k}/{len(sub)} congruent")
pr("")
pr("Per (p mod 8, q mod 8) (ongeordend):")
from collections import defaultdict
tab = defaultdict(lambda: [0, 0])
for r in res:
    key = tuple(sorted((r[1] % 8, r[2] % 8)))
    tab[key][0] += r[5]; tab[key][1] += 1
for key in sorted(tab):
    k, t = tab[key]
    pr(f"  {key}: {k}/{t}")
pr("")
pr("Per f mod 2 / b mod 2:")
for fe in (0, 1):
    sub = [r for r in res if r[3] % 2 == fe]
    pr(f"  f {'even' if fe==0 else 'oneven'}: {sum(r[5] for r in sub)}/{len(sub)}")
for be in (0, 1):
    sub = [r for r in res if r[4] % 2 == be]
    pr(f"  b {'even' if be==0 else 'oneven'}: {sum(r[5] for r in sub)}/{len(sub)}")
pr("")
pr("Opmerking: 2x^2+y^2+8z^2 is mod 8 nooit 5 of 7, dus A = B = 0 en Tunnell is leeg voor m = 5, 7 mod 8 (onder BSD alle congruent);")
pr("de inhoud zit in m = 1, 3 mod 8. Bekend (Genocchi): p = q = 3 mod 8 geeft nooit een congruent pq; de tabel bevestigt 0/6.")
pr("Niet-congruente controles (m, p, q):")
pr("  " + ", ".join(f"{r[0]}={r[1]}*{r[2]}" for r in res if not r[5]))
pr("")
# Kans dat 7 willekeurige rijen uit de controles alle congruent zijn
import itertools
frac = nc / 91
k7 = sum(cong_rijen[:7]); k5 = sum(cong_rijen[:5])
binom = lambda n, k, p: math.comb(n, k) * p**k * (1-p)**(n-k)
pr(f"Maker (5 rijen): {k5}/5 congruent; kans op precies {k5}/5 onder fractie {frac:.3f}: {binom(5,k5,frac):.3f}")
pr(f"Alle 7 rijen: {k7}/7 congruent; kans op precies {k7}/7: {binom(7,k7,frac):.3f}  -> geen afwijking van toeval")
klein = [r for r in res if r[0] <= 230]
nk = sum(r[5] for r in klein)
pr(f"Rijen met pq <= 230: {nk}/{len(klein)} congruent = {nk/len(klein):.3f}")
pr("Congruent-zijn hangt alleen af van (p, q) mod 8 (plus klassengetal-informatie bij m = 1, 3 mod 8), niet van f of b: geen puzzelstructuur.")
pr("")
pr(f"looptijd {time.time()-t0:.2f} s")
open('../results/r16_03.txt', 'w').write('\n'.join(out) + '\n')

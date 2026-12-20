"""Idee 8: de puzzel in F_3[x] (makkelijk: polynomiale tijd) en in Z[i] (even hard als in Z); de afgeleide-obstructie."""
import math, sys, time, random
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import rijen_pqfb

# --- veeltermen over F_3 als lijsten (laag -> hoog), genormaliseerd zonder nullen aan het eind
def trim(a):
    while a and a[-1] == 0: a.pop()
    return a
def add(a, b): return trim([(x+y)%3 for x, y in zip(a + [0]*(len(b)-len(a)), b + [0]*(len(a)-len(b)))])
def sub(a, b): return trim([(x-y)%3 for x, y in zip(a + [0]*(len(b)-len(a)), b + [0]*(len(a)-len(b)))])
def mul(a, b):
    if not a or not b: return []
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] = (r[i+j] + x*y) % 3
    return trim(r)
def divmod_(a, b):
    a = a[:]; q = [0]*max(len(a)-len(b)+1, 1); inv = 1 if b[-1] == 1 else 2
    while len(a) >= len(b) and a:
        c = a[-1]*inv % 3; d = len(a)-len(b); q[d] = c
        for i, y in enumerate(b): a[i+d] = (a[i+d] - c*y) % 3
        trim(a)
    return trim(q), a
def mod(a, b): return divmod_(a, b)[1]
def gcd(a, b):
    while b: a, b = b, mod(a, b)
    if a: inv = 1 if a[-1] == 1 else 2; a = [x*inv % 3 for x in a]
    return a
def powmod(a, e, n):
    r = [1]; a = mod(a, n)
    while e:
        if e & 1: r = mod(mul(r, a), n)
        a = mod(mul(a, a), n); e >>= 1
    return r
X = [0, 1]
def irreducibel(f):
    d = len(f)-1; h = X
    for k in range(1, d//2 + 1):
        h = powmod(h, 3, f)
        if len(gcd(f, sub(h, X))) > 1: return False
    return True
def willekeurig_irreducibel(d):
    while True:
        f = [random.randrange(3) for _ in range(d)] + [1]
        if irreducibel(f): return f
def wortel_kwadraat(n):
    """N met N^2 = n (monisch), coëfficiënt voor coëfficiënt."""
    d = (len(n)-1)//2; N = [0]*(d+1); N[d] = 1
    for k in range(d-1, -1, -1):
        # coefficient van x^{k+d} in N^2: 2*N[k]*N[d] + sum_{i+j=k+d, k<i,j<d} N[i]N[j]
        s = sum(N[i]*N[k+d-i] for i in range(k+1, d) if 0 <= k+d-i < d and k+d-i > k) % 3
        t = (n[k+d] - s) % 3                      # = 2*N[k]*N[d] = 2 N[k]
        N[k] = (t * 2) % 3                        # inverse van 2 is 2
    assert mul(N, N) == trim(n[:]), "geen kwadraat"
    return trim(N)
def ontbind(N):
    """N = p q met p,q irreducibel (mogelijk gelijke graad): onderscheiden-graad + Cantor-Zassenhaus."""
    d = len(N)-1; h = X
    for k in range(1, d//2 + 1):
        h = powmod(h, 3, N); g = gcd(N, sub(h, X))
        if 1 < len(g) < len(N): return g, divmod_(N, g)[0]
        if len(g) == len(N):   # beide factoren van graad k: splitsen
            while True:
                a = [random.randrange(3) for _ in range(d)]; a = trim(a)
                if not a: continue
                g = gcd(N, sub(powmod(a, (3**k - 1)//2, N), [1]))
                if 1 < len(g) < len(N): return g, divmod_(N, g)[0]
    raise ValueError

def toon(f):
    t = [(("" if c == 1 else "2") + ("" if i == 0 else "x" if i == 1 else f"x^{i}")) if i else str(c) for i, c in enumerate(f) if c]
    return " + ".join(reversed(t)) or "0"

random.seed(5); t0 = time.time()
print("De puzzel in F_3[x]: invoer n = (pq)^2, uitvoer (p+q)/2 = 2(p+q). Zeven 'vertaalde' rijen:")
for dp, dq in [(1, 2), (2, 2), (2, 3), (3, 3), (2, 5), (3, 4), (5, 5)]:
    p = willekeurig_irreducibel(dp); q = willekeurig_irreducibel(dq)
    while q == p: q = willekeurig_irreducibel(dq)
    n = mul(mul(p, q), mul(p, q))
    N = wortel_kwadraat(n); a, b = ontbind(N); f = [2*c % 3 for c in add(a, b)]
    ok = sorted([a, b]) == sorted([p, q])
    print(f"  p={toon(p)}, q={toon(q)} | n van graad {len(n)-1} -> f = {toon(f)}  ({'juist' if ok else 'FOUT'})")
print("tijd versus graad (p en q beide van graad d; equivalent met een getal van ~d*1.58 bits):")
for d in (10, 20, 40, 80, 160):
    p = willekeurig_irreducibel(d); q = willekeurig_irreducibel(d)
    n = mul(mul(p, q), mul(p, q)); t1 = time.time()
    N = wortel_kwadraat(n); a, b = ontbind(N); f = [2*c % 3 for c in add(a, b)]
    assert sorted([a, b]) == sorted([p, q])
    print(f"  graad {d:3d} (~{int(2*d*math.log2(3))} bits voor pq): {time.time()-t1:6.2f}s  [proefdeling op een getal van die grootte: ~3^{d} stappen]")

# --- Z[i]
print("\nDe puzzel in Z[i] (Gaussische priemen): rij 4225 = (5·13)^2 met 5 = (2+i)(2-i), 13 = (3+2i)(3-2i).")
pi_, rho = (2, 1), (3, 2)
def gmul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gnorm(a): return a[0]**2 + a[1]**2
pr = gmul(pi_, rho); n = gmul(pr, pr)
print(f"  pi·rho = {pr}, n = (pi·rho)^2 = {n}, norm(n) = {gnorm(n)} = 65^2 = (5·13)^2: de gewone puzzel 4225 zit erin.")
# oplossen: factor de norm van pi*rho (gewone puzzel), dan ggd in Z[i]
Nn = gnorm(pr); p = next(d for d in range(2, Nn) if Nn % d == 0); q = Nn // p
# gaussische priem boven p: zoek a^2+b^2 = p
ga = next((a, b) for a in range(1, p) for b in range(0, p) if a*a+b*b == p)
gb = next((a, b) for a in range(1, q) for b in range(0, q) if a*a+b*b == q)
print(f"  oplossing: ontbind norm {Nn} = {p}·{q} (de gewone puzzel), dan {p} = {ga}·conj, {q} = {gb}·conj; pi+rho = {(pi_[0]+rho[0], pi_[1]+rho[1])}, norm (p+q)... f_Z = ({p}+{q})/2 = {(p+q)//2}.")
print("  Elke oplossing in Z[i] levert via de norm een ontbinding van 65: de Z[i]-puzzel is minstens zo hard als de Z-puzzel (en omgekeerd, via het zoeken van a^2+b^2=p in O(sqrt p)).")

print("\nStelling (afgeleide-obstructie). Zij D: Z->Z met D(ab) = aD(b) + bD(a) en D(p) = c != 0 voor elk priemgetal p.")
print("  Dan D(pq) = c(p+q) = 2c·f, dus f = D(sqrt n)/(2c); omgekeerd geeft f de waarde D(sqrt n). Het berekenen van D op")
print("  semipriemgetallen is dus equivalent met de puzzel. Over F_3[x] bestaat zo'n D in polynomiale tijd (ontbinden is makkelijk,")
print("  zie boven); over Z alleen als het ontbinden van semipriemgetallen makkelijk is. Controle op de 7 rijen met D(p)=1:")
for n_, p, q, f, b in rijen_pqfb():
    assert (p+q) == 2*f
print("  D(sqrt n) = p+q = 2f: 7/7.  Nevenopmerking: de gewone veeltermafgeleide N' = p'q + pq' is NIET deze D (D(irreducibel)=1), maar")
print("  beide zijn over F_3[x] in polynomiale tijd te berekenen, omdat ontbinden daar polynomiaal is.")
print(f"tijd {time.time()-t0:.1f}s")

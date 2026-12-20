"""Ronde 16, idee 4: Pell-signatuur. Familie f^2 - D b^2 = m: D<0 (klassengetal 1) polynomiaal, D>0 = ontbinden."""
import sys, math, time, random
sys.path.insert(0, '.')
from r14_common import controle, rijen_pqfb, is_sq, miller_rabin
random.seed(16)
t0 = time.time()
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ---------- Tonelli-Shanks ----------
def sqrt_mod(n, p):
    n %= p
    if n == 0: return 0
    if pow(n, (p-1)//2, p) != 1: return None
    if p % 4 == 3: return pow(n, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p-1)//2, p) != p-1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q+1)//2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1: tt = tt*tt % p; i += 1
        b = pow(c, 1 << (m-i-1), p)
        m, c, t, r = i, b*b % p, t*b*b % p, r*b % p
    return r

def cornacchia(d, a):
    """x^2 + d y^2 = a, a priem, d < a. Geeft (x, y) of None."""
    r = sqrt_mod(-d, a)
    if r is None: return None
    if r < a - r: r = a - r          # r > a/2
    x0, x1 = a, r
    lim = math.isqrt(a)
    while x1 > lim: x0, x1 = x1, x0 % x1
    rest = a - x1*x1
    if rest % d: return None
    y2 = rest // d
    if not is_sq(y2): return None
    return x1, math.isqrt(y2)

def priem_cijfers(c):
    while True:
        p = random.randrange(10**(c-1), 10**c) | 1
        if miller_rabin(p, 12): return p

pr("(a) D < 0: duale puzzel 'gegeven a = f^2 + |D| b^2, vind f' via veralgemeende Cornacchia (sqrt(-|D|) mod a + Euclides).")
pr("Zeven rijen:")
pr(f"{'rij':>6} {'f':>3} {'b':>3} {'a2=f^2+2b^2':>12} {'a3=f^2+3b^2':>12}  resultaat D=-2 / D=-3")
for n, p, q, f, b in rijen_pqfb():
    a2, a3 = f*f + 2*b*b, f*f + 3*b*b
    res = []
    for d, a in ((2, a2), (3, a3)):
        if miller_rabin(a):
            s = cornacchia(d, a)
            ok = s == (f, b)
            res.append(f"D=-{d}: ({s[0]},{s[1]}) {'OK' if ok else 'FOUT'}")
        else:
            res.append(f"D=-{d}: a={a} samengesteld, overgeslagen")
    pr(f"{n:>6} {f:>3} {b:>3} {a2:>12} {a3:>12}  " + " | ".join(res))

pr("")
pr("Controles (91): alle a = f^2 + d b^2 die priem zijn, teruggerekend:")
for d in (1, 2, 3, 7):
    tot = ok = 0
    for n, p, q, f, b in controle(50):
        a = f*f + d*b*b
        if miller_rabin(a):
            tot += 1
            s = cornacchia(d, a)
            ok += (s == (f, b))
    pr(f"  D=-{d}: {ok}/{tot} priem-gevallen correct")

pr("")
pr("Grote instantie: p, q van 100 cijfers, a = f^2 + |D| b^2 priem (201 cijfers), f en b terug:")
for d in (2, 3):
    while True:
        p, q = sorted((priem_cijfers(100), priem_cijfers(100)))
        f, b = (p+q)//2, (q-p)//2
        a = f*f + d*b*b
        if miller_rabin(a, 8): break
    t1 = time.time(); s = cornacchia(d, a); dt = time.time() - t1
    pr(f"  D=-{d}: a heeft {len(str(a))} cijfers; Cornacchia {dt*1000:.1f} ms; f,b correct: {s == (f, b)}; p = f-b priem: {miller_rabin(s[0]-s[1])}")

# ---------- (b) D > 0 ----------
pr("")
pr("(b) D = +2: x^2 - 2 y^2 = m = pq. Eenheid 3+2*sqrt(2) (norm 1) en 1+sqrt(2) (norm -1); oplossingen bestaan <=> p, q = +-1 mod 8.")

def oplossingen(m, Y):
    sols = []
    for y in range(0, Y+1):
        x2 = m + 2*y*y
        if is_sq(x2): sols.append((math.isqrt(x2), y))
    return sols

def reduceer(x, y):
    """Breng (x,y) met x^2-2y^2=m>0 naar de fundamentele kamer: minimaliseer |y| door deling door de eenheid 3+2sqrt2 (en teken)."""
    x, y = abs(x), abs(y)
    while True:
        x2, y2 = 3*x - 4*y, abs(3*y - 2*x)   # (x+y sqrt2)(3-2 sqrt2)
        if x2 <= 0 or y2 >= y: return (x, y)
        x, y = x2, y2

def factor_uit(m, s1, s2):
    (x, y), (x2, y2) = s1, s2
    g1 = math.gcd(x*x2 - 2*y*y2, m)
    g2 = math.gcd(x*y2 - x2*y, m)
    for g in (g1, g2, math.gcd(x*x2 + 2*y*y2, m), math.gcd(x*y2 + x2*y, m)):
        if 1 < g < m: return g
    return None

leg = lambda p: 1 if p % 8 in (1, 7) else -1
alle = rijen_pqfb() + controle(50)
n_exist = n_two = n_fac = 0
details = []
for n, p, q, f, b in alle:
    m = p*q
    cond = leg(p) == 1 and leg(q) == 1
    sols = oplossingen(m, 3*math.isqrt(m) + 20)
    klassen = {}
    for s in sols:
        r = reduceer(*s)
        klassen.setdefault(r, s)
    ex = len(sols) > 0
    assert ex == cond, (m, sols, cond)
    if ex:
        n_exist += 1
        reps = list(klassen.keys())
        # kies twee niet-geconjugeerde klassen (conjugatie y -> -y heeft dezelfde gereduceerde |y|, dus zoek echte verschillende)
        g = None
        for i in range(len(reps)):
            for j in range(i+1, len(reps)):
                g = factor_uit(m, reps[i], reps[j])
                if g: break
            if g: break
        if g is None and len(reps) >= 1:
            # probeer met geconjugeerde
            for i in range(len(reps)):
                for j in range(len(reps)):
                    if i == j: continue
                    g = factor_uit(m, reps[i], (reps[j][0], -reps[j][1]))
                    if g: break
                if g: break
        if len(reps) >= 2: n_two += 1
        if g: n_fac += 1
        details.append((m, p, q, len(reps), reps[:4], g))
pr(f"Van 98 getallen heeft {n_exist} een oplossing (precies de {sum(1 for n,p,q,f,b in alle if leg(p)==leg(q)==1)} met p, q = +-1 mod 8); "
   f"{n_two} daarvan >= 2 gereduceerde klassen; factor via ggd(x x' - 2 y y', m) gevonden bij {n_fac}/{n_exist}.")
pr("Voorbeelden (m = p*q, #klassen, gereduceerde (x,y), gevonden factor):")
for d in details[:12]:
    pr(f"  {d[0]}={d[1]}*{d[2]}: {d[3]} klassen {d[4]} -> factor {d[5]}")
pr("Stelling (Euler-type): (x+y sqrt2)(x'-y' sqrt2) heeft norm m^2; bij niet-geassocieerde oplossingen is ggd(x x' - 2 y y', m) een echte factor.")
pr("Zeven rijen: 15 (3,5), 21 (3,7), 39, 65 (5,13), 91, 115, 209 (11,19): alleen rijen met beide priemen = +-1 mod 8 hebben oplossingen:")
for n, p, q, f, b in rijen_pqfb():
    m = p*q
    sols = oplossingen(m, 3*math.isqrt(m)+20)
    pr(f"  m={m}: p%8={p%8}, q%8={q%8}: {'oplossingen ' + str(sols[:3]) if sols else 'geen oplossing (2 geen QR mod p of q)'}")

# grote instantie: p, q ~ 10^6 met +-1 mod 8: zoekkosten van EEN oplossing
pr("")
pr("Kosten van het vinden van een oplossing bij D = +2 (brute force in y), p, q ~ 10^6, p, q = +-1 mod 8:")
P = [x for x in range(1000000, 1003000) if miller_rabin(x) and x % 8 in (1, 7)]
p, q = P[0], P[1]; m = p*q
t1 = time.time(); sols = oplossingen(m, 1100000); dt = time.time() - t1
pr(f"  m = {p}*{q}: {len(sols)} oplossingen met y <= 1.1e6 in {dt:.2f} s: {sols[:4]}")
if len(sols) >= 2:
    reps = {}
    for s in sols: reps.setdefault(reduceer(*s), s)
    reps = list(reps)
    g = None
    for i in range(len(reps)):
        for j in range(i+1, len(reps)):
            g = factor_uit(m, reps[i], reps[j])
            if g: break
        if g: break
    pr(f"  klassen {len(reps)}, factor uit twee klassen: {g} ({'juist' if g in (p,q) else 'niet gevonden'})")
pr("  De y-zoektocht kost O(sqrt m) net als proefdeling: een oplossing van x^2 - 2y^2 = m vinden is hier niet goedkoper dan ontbinden,")
pr("  en twee oplossingen geven de ontbinding. Signatuur beslist: D < 0 (klassengetal 1) polynomiaal, D > 0 equivalent met ontbinden.")
pr(f"looptijd {time.time()-t0:.2f} s")
open('../results/r16_04.txt', 'w').write('\n'.join(out) + '\n')

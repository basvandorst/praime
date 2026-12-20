#!/usr/bin/env python3
# Onafhankelijke controle (review) van de 8 "nieuw"-kaarten uit Ronde 2 (FINDINGS.md, artifact/getalregel-tester.html).
# Alleen standaardbibliotheek. Draaien met:  python3 -I code/review_ronde2.py > results/review_ronde2.txt
import math, random, time, sys

t_start = time.time()
def primes(N):
    s = bytearray([1]) * (N + 1); s[0] = s[1] = 0
    for i in range(2, int(N ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(N + 1) if s[i]]

P = primes(100000); Pset = set(P)
LIM = 5000
semis = sorted((p * q, p, q) for i, p in enumerate(P) if p > 2 and p * 3 <= LIM
               for q in P[i + 1:] if p * q <= LIM)
print(f"{len(semis)} oneven semipriemen p<q met n <= {LIM}")

def ceilsqrt(n):
    k = math.isqrt(n)
    return k if k * k == n else k + 1

# ---------------------------------------------------------------- A: eerste herhaald kwadraat (letterlijk)
def A_first_repeat(n):
    seen = set()
    for k in range(1, n):
        r = k * k % n
        if r in seen: return k
        seen.add(r)
    return None

# ---------------------------------------------------------------- A2: versneld (grenzen + geheugenvrij + zeef mod M)
M = 55440
SQM = bytearray(M)
for x in range(M): SQM[x * x % M] = 1
_okcache = {}
def oklist(nm):
    if nm not in _okcache:
        _okcache[nm] = [r for r in range(M) if SQM[(r * r - nm) % M]]
    return _okcache[nm]
def A_fast(n, maxtests=10 ** 7):
    """Geeft (k, aantal kwadraattests) of (None, tests). k zoals in de JS-kaart herhaling2."""
    k0 = ceilsqrt(n); kmax = (n + 9) // 6
    ok = oklist(n % M); tests = 0
    base = (k0 // M) * M
    while base <= kmax:
        for r in ok:
            k = base + r
            if k < k0: continue
            if k > kmax: return None, tests
            tests += 1
            if tests > maxtests: return 'afgebroken', tests
            m2 = k * k - n; b = math.isqrt(m2)
            if b * b == m2: return k, tests
        base += M
    return None, tests
def fermat_plain(n):
    """kleinste a >= ceil(sqrt n) met a^2 - n kwadraat, zonder bovengrens (referentie)."""
    a = ceilsqrt(n)
    while a <= (n + 1) // 2:
        m2 = a * a - n; b = math.isqrt(m2)
        if b * b == m2: return a
        a += 1
    return None

# ---------------------------------------------------------------- K: cijfersommen in alle grondtallen
def sb(m, b):
    s = 0
    while m: s += m % b; m //= b
    return s
def Asum(m): return sum(sb(m, b) for b in range(2, m + 1))
def K(n):
    D = Asum(n) - Asum(n - 1)
    num = n + 1 - D
    return num / 2 if num % 2 else num // 2

# ---------------------------------------------------------------- C: dubbele cosinussom (float)
def C_raw(n):
    s = 0.0
    for k in range(2, n):
        for j in range(k): s += math.cos(2 * math.pi * j * n / k)
    return s

# ---------------------------------------------------------------- S: regelmatige veelhoeken (letterlijk banen tellen)
def S_count(n):
    seen = set()
    for s in range(1, n):
        vis = bytearray(n)
        for i in range(n):
            if vis[i]: continue
            orb = []; x = i
            while True:
                vis[x] = 1; orb.append(x); x = (x + s) % n
                if x == i: break
            if len(orb) >= 3: seen.add(tuple(sorted(orb)))
    return len(seen)
def S_formula(n):  # onafhankelijke telling: voor elke deler d>=3 van n zijn er n/d regelmatige d-hoeken
    return sum(n // d for d in range(3, n + 1) if n % d == 0)

# ---------------------------------------------------------------- X: draaisymmetrische bitrijtjes
def mobius(d):
    r = 1; x = d; k = 2
    while k * k <= x:
        if x % k == 0:
            x //= k
            if x % k == 0: return 0
            r = -r
        k += 1
    if x > 1: r = -r
    return r
def X_periodic(n): return 2 ** n - sum(mobius(d) * 2 ** (n // d) for d in range(1, n + 1) if n % d == 0)
def X_brute_full(n):   # alle echte rotaties 1..n-1
    mask = (1 << n) - 1; c = 0
    for s in range(1 << n):
        for d in range(1, n):
            if ((s >> d) | (s << (n - d))) & mask == s: c += 1; break
    return c
def X_brute_div(n):    # alleen rotaties over echte delers (equivalent, sneller)
    mask = (1 << n) - 1; c = 0; ds = [d for d in range(1, n) if n % d == 0]
    for s in range(1 << n):
        for d in ds:
            if ((s >> d) | (s << (n - d))) & mask == s: c += 1; break
    return c
def X_rule(n):
    r = X_periodic(n) + 2
    bits = [i for i in range(r.bit_length()) if r >> i & 1]
    return (bits[0] + bits[1]) / 2 if len(bits) == 2 else None

# ---------------------------------------------------------------- G: grondtal met periode 2
def G_rule(n):
    for b in range(2, n):
        if math.gcd(b, n) != 1: continue
        if b % n != 1 and b * b % n == 1:
            g = math.gcd(b - 1, n)
            return ((g + n // g) / 2, b, g) if 1 < g < n else (None, b, g)
    return (None, None, None)
def period_of_1_over_n(n, b):   # echte periode van 1/n in grondtal b (alleen zinvol als ggd(b,n)=1)
    x = 1 % n; L = 0
    while True:
        x = x * b % n; L += 1
        if x == 1 % n: return L

# ---------------------------------------------------------------- I: inverse kwadraatafstanden tot primitieve eenheidswortels
def I_rule(n):
    S = 0.0
    for k in range(1, n):
        if math.gcd(k, n) == 1:
            d = 2 * math.sin(math.pi * k / n); S += 1 / (d * d)
    v = (n + 1) ** 2 - 12 * S
    if v < 0: return None, S, v
    r = math.sqrt(v); ri = round(r)
    return (ri / 2 if abs(ri - r) < 1e-6 * max(1, r) else None), S, v

# ================================================================ 1. alle semipriemen n <= 5000
print("\n=== 1. Alle oneven semipriemen p<q, n <= 5000 ===")
bad = {k: [] for k in 'A A2 K S X G I'.split()}
eq_sqrt = eq_top = 0; bound_viol = []; equiv_viol = []
for n, p, q in semis:
    f = (p + q) // 2
    k0 = ceilsqrt(n); top = (n + 9) // 6
    if not (k0 <= f <= (n + 9) / 6): bound_viol.append((n, p, q, f, k0, top))
    if f == k0: eq_sqrt += 1
    if 6 * f == n + 9: eq_top += 1
    a = A_first_repeat(n)
    if a != f: bad['A'].append((n, p, q, f, a))
    # equivalentie "rest herhaalt bij k" <=> "k^2 - n kwadraat" voor de eerste k
    m2 = a * a - n
    if m2 < 0 or math.isqrt(m2) ** 2 != m2: equiv_viol.append((n, a))
    a2, _ = A_fast(n)
    if a2 != f: bad['A2'].append((n, p, q, f, a2))
    if K(n) != f: bad['K'].append((n, p, q, f, K(n)))
    x = X_rule(n)
    if x != f: bad['X'].append((n, p, q, f, x))
    g, b, gg = G_rule(n)
    if g != f: bad['G'].append((n, p, q, f, g, b, gg))
    iv, _, _ = I_rule(n)
    if iv != f: bad['I'].append((n, p, q, f, iv))
for key, name in [('A', 'A  eerste herhaald kwadraat'), ('A2', 'A2 versneld (grenzen+zeef M=55440)'),
                  ('K', 'K  cijfersommen alle grondtallen'), ('X', 'X  bitrijtjes 2^p+2^q-2'),
                  ('G', 'G  grondtal periode 2'), ('I', 'I  eenheidswortels J2')]:
    print(f"{name:40s} fouten: {len(bad[key])}/{len(semis)}  {bad[key][:5]}")
print(f"grenzen ceil(sqrt n) <= f <= (n+9)/6: schendingen {len(bound_viol)} {bound_viol[:5]}; "
      f"f == ceil(sqrt n) bij {eq_sqrt} semipriemen; f == (n+9)/6 bij {eq_top} (= aantal met p=3: {sum(1 for n,p,q in semis if p==3)})")
print(f"equivalentie 'eerste herhaling bij k' <=> 'k^2 - n is kwadraat' (semipriemen): schendingen {len(equiv_viol)} {equiv_viol[:5]}")
print(f"(n+9)/6 geheel voor alle n met 3|n: {all((n+9)%6==0 for n,p,q in semis if p==3)}")

# C en S alleen tot 600 (O(n^2))
print("\n--- C (cosinus) en S (veelhoeken) voor n <= 600 ---")
badC = []; maxdev = 0.0; badS = []; badS2 = []
for n, p, q in semis:
    if n > 600: break
    f = (p + q) // 2
    s = C_raw(n); maxdev = max(maxdev, abs(s - round(s)))
    if round(s) != 2 * f: badC.append((n, s))
    cnt = S_count(n)
    if (cnt - 1) != 2 * f or cnt % 2 == 0: badS.append((n, cnt))
    if cnt != S_formula(n): badS2.append((n, cnt, S_formula(n)))
nC = sum(1 for n, p, q in semis if n <= 600)
print(f"C  dubbele cosinussom: fouten {len(badC)}/{nC}, grootste afwijking van geheel getal {maxdev:.2e}")
print(f"S  veelhoeken (banen letterlijk geteld): fouten {len(badS)}/{nC} {badS[:5]}; afwijking t.o.v. som_{{d|n,d>=3}} n/d: {len(badS2)}")
print(f"   n=15: {S_count(15)} veelhoeken (verwacht 9)")

# X brute force
print(f"\nX brute force: n=15 alle rotaties {X_brute_full(15)}, Möbius {X_periodic(15)}, 2^3+2^5-2 = {2**3+2**5-2}")
print(f"X brute force: n=21 (rotaties over delers) {X_brute_div(21)}, Möbius {X_periodic(21)}, 2^3+2^7-2 = {2**3+2**7-2}")
print(f"X brute force: n=9 alle rotaties {X_brute_full(9)}, Möbius {X_periodic(9)}  (n=p^2: N+2 = {X_periodic(9)+2} = {bin(X_periodic(9)+2)})")

# K detail
print(f"\nK detail: A(15) = {Asum(15)}, A(14) = {Asum(14)}, D = {Asum(15)-Asum(14)}  (FINDINGS: 60, 52, 8)")
print("K: de tussenstap in FINDINGS 'D = (n-1) - som(b-1) + 1' geeft voor n=15:", (15 - 1) - (2 + 4) + 1, "(moet 8 zijn: juiste tussenstap is (n-2) - som(b-1) + 1 =", (15 - 2) - (2 + 4) + 1, ")")

# G detail: periode echt controleren
print("\nG detail (n, b, periode van 1/n in grondtal b, ggd(b-1,n)):")
for n in [15, 21, 39, 55, 57, 33, 35]:
    g, b, gg = G_rule(n)
    print(f"  n={n}: b={b}, periode={period_of_1_over_n(n,b)}, ggd={gg}, f={g}")
# bestaat er een kleiner b met periode 2 maar ggd(b,n) != 1 (onzuiver repeterend)? -> niet van toepassing, maar controleren of de code dat overslaat
print("G: controle dat voor alle semipriemen het gevonden b < n-1 en b^2 = 1 mod n:",
      all((lambda r: r[1] < n - 1 and r[1] * r[1] % n == 1)(G_rule(n)) for n, p, q in semis if n <= 1500))

# ================================================================ 2. randgevallen (geen semipriem)
print("\n=== 2. Randgevallen: wat geven de regels buiten de semipriemen? (f-kolom = (p+q)/2 bestaat niet) ===")
print(f"{'n':>8} {'type':14} {'A':>6} {'A2':>6} {'K':>7} {'S':>8} {'X':>7} {'G':>8} {'I':>8} {'C':>7}")
cases = [(3, 'priem'), (7, 'priem'), (97, 'priem'), (9, 'p^2'), (25, 'p^2'), (49, 'p^2'), (27, 'p^3'), (45, 'p^2 q'), (75, 'p q^2'),
         (105, 'pqr'), (165, 'pqr'), (1155, 'pqrs'), (315, 'p^2 q r'), (385, 'pqr'), (2431, 'pqr 11.13.17')]
for n, typ in cases:
    a = A_first_repeat(n); a2 = A_fast(n)[0]; k = K(n); s = (S_count(n) - 1) / 2 if n <= 600 else '-'
    x = X_rule(n); g = G_rule(n)[0]; iv = I_rule(n)[0]; c = C_raw(n) / 2 if n <= 600 else '-'
    print(f"{n:>8} {typ:14} {str(a):>6} {str(a2):>6} {str(k):>7} {str(s):>8} {str(x):>7} {str(g):>8} {str(iv):>8} {str(c):>7}")

# origineel vs versneld op ALLE oneven samengestelde n <= 5000
print("\nVersneld (kleinste k>=ceil(sqrt n), k<=(n+9)/6, k^2-n kwadraat) vs origineel (eerste herhaalde rest), alle oneven samengestelde n <= 5000:")
diff = []; tot = 0
for n in range(9, LIM + 1, 2):
    if n in Pset: continue
    tot += 1
    a = A_first_repeat(n); a2 = A_fast(n)[0]
    if a != a2: diff.append((n, a, a2))
print(f"  {tot} getallen, {len(diff)} verschillen; eerste: {diff[:12]}")
diff_sq = [(n, A_first_repeat(n), fermat_plain(n)) for n in range(9, LIM + 1, 2) if n not in Pset and A_first_repeat(n) != fermat_plain(n)]
print(f"  origineel vs Fermat-zonder-bovengrens: {len(diff_sq)} verschillen; eerste: {diff_sq[:12]}")
print("  n=400000003 = 13*1783*17257: eerste herhaalde rest =", A_first_repeat(400000003), "(FINDINGS: 20218 = (17257+23179)/2)")

# ================================================================ 3. tabel uit de sectie 07:40
print("\n=== 3. Tabel 07:40: naief = f, grenzen = f - ceil(sqrt n) + 1, zeef = aantal kwadraattests met M=55440 ===")
table = [(77, 9, 1, 1), (69, 13, 5, 1), (187, 14, 1, 1), (201, 35, 21, 1), (267, 46, 30, 2), (287, 24, 8, 1), (2669, 87, 36, 1),
         (10403, 102, 1, 1), (1022117, 1011, 1, 1), (3000009, 500003, 498271, 11648), (8999997, 1500001, 1497002, 19441)]
for n, f_cl, gr_cl, zeef_cl in table:
    k, tests = A_fast(n, maxtests=10 ** 8)
    gr = k - ceilsqrt(n) + 1 if k else None
    okflag = (k == f_cl and gr == gr_cl and tests == zeef_cl)
    print(f"  n={n:>8}: f={k} (tabel {f_cl}), grenzen={gr} (tabel {gr_cl}), zeef={tests} (tabel {zeef_cl})  {'OK' if okflag else 'AFWIJKING'}")
ok55440 = len(oklist(3000009 % M)); print(f"  zeefdichtheid voor n=3000009: {ok55440}/{M} = {100*ok55440/M:.2f}% van de k blijft over")
dens = [len(oklist(n % M)) / M for n, p, q in semis[:200]]
print(f"  zeefdichtheid over 200 semipriemen: min {100*min(dens):.2f}%, max {100*max(dens):.2f}% (FINDINGS: 0,6-3,3%)")

# ================================================================ 4. willekeurige grote semipriemen
random.seed(2026)
print("\n=== 4a. 30 willekeurige semipriemen, p<q priem <= 1e5 (n tot 1e10): regel A2 versneld ===")
P3 = [p for p in P if p > 2]
cnt_ok = 0
for _ in range(30):
    p, q = sorted(random.sample(P3, 2)); n = p * q; f = (p + q) // 2
    t = time.time(); k, tests = A_fast(n, maxtests=5 * 10 ** 6); dt = time.time() - t
    ok = (k == f); cnt_ok += ok
    print(f"  n={n:>11} = {p:>5} * {q:>5}  f={f:>6}  A2={k}  tests={tests:>7}  scan f-ceil(sqrt n)={f-ceilsqrt(n):>8}  {dt*1000:7.1f} ms  {'OK' if ok else 'FOUT'}")
print(f"  A2 goed: {cnt_ok}/30")

print("\n=== 4b. 30 willekeurige semipriemen met n <= 3e5: K, X, G, I, A, A2 ===")
Pm = [p for p in P if 2 < p <= 1000]
res = {k: 0 for k in 'A A2 K X G I'.split()}; fails = []
for _ in range(30):
    while True:
        p = random.choice(Pm); q = random.choice([r for r in P if r > p and r * p <= 300000] or [None])
        if q: break
    n = p * q; f = (p + q) // 2
    vals = {'A': A_first_repeat(n), 'A2': A_fast(n)[0], 'K': K(n), 'X': X_rule(n), 'G': G_rule(n)[0], 'I': I_rule(n)[0]}
    for k_, v in vals.items():
        if v == f: res[k_] += 1
        else: fails.append((n, p, q, f, k_, v))
    print(f"  n={n:>7} = {p:>4} * {q:>5}  f={f:>6}  " + "  ".join(f"{k_}={v}" for k_, v in vals.items()))
print("  goed:", res, " fouten:", fails)

print("\n=== 4c. K en G aan de JS-grens: K tot 1e6, G tot 3e6 ===")
for p, q in [(3, 333331), (997, 1003), (769, 1297), (3, 999983)]:
    n = p * q; f = (p + q) // 2
    if n <= 10 ** 6:
        t = time.time(); k = K(n); print(f"  K  n={n} = {p}*{q}: {k} (f={f}) {'OK' if k==f else 'FOUT'}  {time.time()-t:.1f}s")
    if n <= 3 * 10 ** 6:
        t = time.time(); g = G_rule(n); print(f"  G  n={n} = {p}*{q}: {g[0]} (b={g[1]}, ggd={g[2]}; f={f}) {'OK' if g[0]==f else 'FOUT'}  {time.time()-t:.1f}s")
print("  997*1003: 1003 = 17*59, dus geen semipriem — alleen ter illustratie van de randgevallen")

print("\n=== 4d. I (eenheidswortels) numeriek aan de JS-grens n ~ 3e5 (float64, zoals in JS): afwijking 12S - J2 ===")
worst = (0, None)
near = [(p, q) for p in P if 400 <= p <= 600 for q in P if p < q and 290000 <= p * q <= 300000]
for p, q in near[:12]:
    n = p * q; f = (p + q) // 2; J2 = (p * p - 1) * (q * q - 1)
    iv, S, v = I_rule(n); err = 12 * S - J2; r = math.sqrt(v)
    worst = max(worst, (abs(err), n))
    print(f"  n={n} = {p}*{q}: f={f}, I={iv}, 12S-J2 = {err:+.3e}, |sqrt(v) - (p+q)| = {abs(r-(p+q)):.2e} (tolerantie {1e-6*r:.2e})  {'OK' if iv==f else 'NaN/FOUT'}")
print(f"  grootste |12S - J2|: {worst}")

print(f"\nTotale rekentijd: {time.time()-t_start:.0f} s")

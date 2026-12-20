"""Ronde 17, idee 1: het getal 12. Makerpriemen {3,5,7,13} = oneven priemen p met (p-1) | 12 = oneven priemdelers van 2^12 - 1."""
import sys, math, time, itertools, random
sys.path.insert(0, '.')
from r14_common import priemen, rijen_pqfb, controle

t0 = time.time()
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); out.append(s); print(s)

MAKER = {3, 5, 7, 13}
PR = priemen(5000)
odd_pr = [p for p in PR if p > 2]

# 1. Twee karakteriseringen
S12 = {p for p in odd_pr if 12 % (p - 1) == 0}
T12 = set()
x = 2**12 - 1
for p in odd_pr:
    while x % p == 0:
        T12.add(p); x //= p
P("S_12 = {p oneven priem: p-1 | 12} =", sorted(S12), "; T_12 = oneven priemdelers van 2^12-1 = 4095 =", sorted(T12))
P("Beide gelijk aan makerpool {3,5,7,13}:", S12 == MAKER and T12 == MAKER)
P("Opmerking: p-1 | k  =>  p | 2^k - 1 (Fermat), dus S_k ⊆ T_k altijd.")

# 2. Voor k = 2..200: S_k en T_k
def S(k): return frozenset(p for p in odd_pr if k % (p - 1) == 0)
def T(k):
    x = 2**k - 1; s = set()
    for p in odd_pr:
        if x % p == 0: s.add(p)
    # alleen kleine priemdelers (< 5000); grote delers tellen niet mee voor "exact {3,5,7,13}" als cofactor > 1
    rest = x
    for p in s:
        while rest % p == 0: rest //= p
    return frozenset(s), rest

ks_S = [k for k in range(2, 201) if S(k) == MAKER]
ks_T = []
for k in range(2, 201):
    s, rest = T(k)
    if s == MAKER and rest == 1: ks_T.append(k)
P("k in 2..200 met S_k = {3,5,7,13} exact:", ks_S)
P("k in 2..200 met T_k = {3,5,7,13} exact (geen andere oneven priemdeler):", ks_T)

def bs(pool):
    pairs = list(itertools.combinations(sorted(pool), 2))
    return [(q - p) // 2 for p, q in pairs]

def een_dubbel_b(pool):
    b = bs(pool)
    return len(b) == 6 and len(set(b)) == 5

ks4 = [k for k in range(2, 201) if len(S(k)) == 4]
P("k met |S_k| = 4:", ks4, "-> S_k:", [sorted(S(k)) for k in ks4])
P("  daarvan met precies één dubbel b onder de 6 paren:", [k for k in ks4 if een_dubbel_b(S(k))],
  " (b-lijsten:", {k: bs(S(k)) for k in ks4}, ")")
# alle verschillende S_k-viertallen
S4sets = sorted({S(k) for k in ks4}, key=sorted)
P("Verschillende viertallen S_k:", [sorted(s) for s in S4sets])

# 3. Kans onder willekeurige 4-sets uit eerste 8 / 12 oneven priemen dat alle p-1 een gemeenschappelijk veelvoud <= L hebben
def lcm(a, b): return a * b // math.gcd(a, b)
for npool in (8, 12):
    pool = odd_pr[:npool]
    sets = list(itertools.combinations(pool, 4))
    for L in (12, 24, 60):
        n_ok = sum(1 for s in sets if math.prod([1]) and __import__('functools').reduce(lcm, [p - 1 for p in s]) <= L)
        P(f"eerste {npool} oneven priemen ({pool[0]}..{pool[-1]}): 4-sets met lcm(p-1) <= {L}: {n_ok}/{len(sets)} = {n_ok/len(sets):.4f}")
    # welke sets hebben lcm <= 12
    ok12 = [s for s in sets if __import__('functools').reduce(lcm, [p - 1 for p in s]) <= 12]
    P(f"  sets met lcm(p-1) <= 12 uit eerste {npool}:", [list(s) for s in ok12])

# 4. Pollard p-1: één exponentiatie a^{lcm(1..B)} - 1 (naïef) én de trapsgewijze versie (exponent per priemmacht, ggd na elke stap)
def pminus1_naief(m, B, a=2):
    E = 1
    for i in range(1, B + 1): E = lcm(E, i)
    return math.gcd(pow(a, E, m) - 1, m), E

def pminus1_traps(m, B, a=2):
    """Vermenigvuldig de exponent stap voor stap met priemen <= B (herhaald tot priemmacht > B); eerste stap met echte factor."""
    x = a % m; stap = 0
    for pr in PR:
        if pr > B: break
        pk = pr
        while pk <= B:
            x = pow(x, pr, m); stap += 1
            g = math.gcd(x - 1, m)
            if 1 < g < m: return g, stap, pr
            if g == m: return m, stap, pr
            pk *= pr
    return 1, stap, None

rijen = rijen_pqfb()
ctrl = controle(50)
for B in (13, 7):
    E = 1
    for i in range(1, B + 1): E = lcm(E, i)
    P(f"Pollard p-1, B = {B}, exponent lcm(1..{B}) = {E}, basis a = 2:")
    res = [(p*q, pminus1_naief(p*q, B)[0]) for n, p, q, f, b in rijen]
    P("  naïef (één exponentiatie), zeven rijen (m, ggd):", res, "-> echte factor:", sum(1 for m, g in res if 1 < g < m), "/7")
    res2 = [(p*q,) + pminus1_traps(p*q, B) for n, p, q, f, b in rijen]
    P("  trapsgewijs (m, ggd, stap, priem waarbij gevonden):", res2, "-> echte factor:", sum(1 for m, g, st, pr in res2 if 1 < g < m), "/7")
    n_naief = sum(1 for n, p, q, f, b in ctrl if 1 < pminus1_naief(p*q, B)[0] < p*q)
    n_both = sum(1 for n, p, q, f, b in ctrl if pminus1_naief(p*q, B)[0] == p*q)
    n_traps = sum(1 for n, p, q, f, b in ctrl if 1 < pminus1_traps(p*q, B)[0] < p*q)
    P(f"  controles (91): naïef {n_naief}/91 echte factor, {n_both}/91 ggd = m (beide priemen tegelijk 'te glad'); trapsgewijs {n_traps}/91")
P("Waarom naïef faalt op de maker: ord_m(2) | 12 voor alle vijf maker-m (2^12 ≡ 1 mod 3, 5, 7, 13), dus 2^{lcm(1..B)} ≡ 1 mod m zodra 12 | lcm: ggd = m. "
  "Maximale gladheid van p-1 én q-1 maakt de één-stapsversie blind; de trapsgewijze versie scheidt ze op het verschil in orde.")
for n, p, q, f, b in rijen:
    m = p*q
    if not (1 < pminus1_traps(m, 13)[0] < m):
        P(f"  rij m = {m}: a = 2 faalt trapsgewijs (ord_{p}(2) en ord_{q}(2) vallen op dezelfde stap samen); met a = 3:", pminus1_traps(m, 13, a=3))
# aantal stappen trapsgewijs voor de makerrijen vs controles
st_maker = [pminus1_traps(p*q, 13)[1] for n, p, q, f, b in rijen[:5]]
st_ctrl = sorted(pminus1_traps(p*q, 13)[1] for n, p, q, f, b in ctrl if 1 < pminus1_traps(p*q, 13)[0] < p*q)
P("  stappen trapsgewijs makerrijen:", st_maker, "; controles mediaan:", st_ctrl[len(st_ctrl)//2] if st_ctrl else None, "max:", st_ctrl[-1] if st_ctrl else None)

# Alle p-1 van de maker zijn delers van 12: maximale gladheid
P("p-1 van makerpriemen:", {p: p - 1 for p in sorted(MAKER)}, "; alle delers van 12:", all(12 % (p - 1) == 0 for p in MAKER))
P("Eerlijk: Pollard p-1 is bekend (1974); nieuw is de karakterisering van de makerpool als S_12 = T_12 en de gevolgtrekking dat de rijen maximaal glad zijn.")
P(f"looptijd {time.time() - t0:.2f} s")
open('../results/r17_01.txt', 'w').write('\n'.join(out) + '\n')

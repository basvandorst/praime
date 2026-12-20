"""V01 periodelengte ord_p(10) tegen p. De punt (p, ord_p(10)) ligt onder de diagonaal y = p-1 (want ord | p-1);
de volledig-reptende priemen (ord = p-1, 1/p heeft maximale periode) liggen PAL op die diagonaal. Kleur = pariteit van
de periode = Legendre (10/p) via pow(10,(p-1)//2,p): even periode ⟺ (10/p) = -1 (Gauss 1801). Dichtheid van de
reptende priemen → Artin 1927 met constante 0,3739558 (voor basis 10, kwadraatvrij deel 10 ≡ 2 mod 4: geen correctie)."""
import sys, time
sys.path.insert(0, 'code'); import r32_common as C
t0 = time.time()

def order(p):
    n = p - 1; divs = []; j = 1
    while j * j <= n:
        if n % j == 0: divs += [j, n // j]
        j += 1
    for d in sorted(set(divs)):
        if pow(10, d, p) == 1: return d
    return n

# ---- data: priemen tot 5020 voor het beeld ----
PB = [p for p in C.priemen(5020) if p not in (2, 5)]
DAT = []                                              # (p, ord, legendre, reptend)
for p in PB:
    o = order(p); leg = C.legendre(10, p); DAT.append((p, o, leg, o == p - 1))

# ---- controlemeting tot 10^5 ----
PM = [p for p in C.priemen(100_000) if p not in (2, 5)]
rept = even = 0
for p in PM:
    if order(p) == p - 1: rept += 1
    if pow(10, (p - 1) // 2, p) == p - 1: even += 1
n = len(PM)
print(f'priemen (≠2,5) tot 10^5: {n}')
print(f'volledig-reptend (ord=p-1): {rept}  aandeel {rept/n:.4f}   Artin 0,3739558')
print(f'even periode ((10/p)=-1):   {even}  aandeel {even/n:.4f}   verwacht 0,5000')
# sanity: elke reptende priem heeft even periode (p-1 even) dus (10/p)=-1
assert all(leg == -1 for p, o, leg, r in DAT if r and p > 3), 'reptend ⟹ (10/p)=-1'
print('controle: elke reptende priem heeft (10/p) = -1  OK')

# ---- beeld ----
BLAUW = (44, 104, 214); ORANJE = (235, 142, 26); ROOD = (210, 36, 40); FLAUW = (205, 205, 200)
def teken(v, r):
    # diagonaal y = p-1 (bovengrens) en halve lijn y=(p-1)/2
    v.lijn(max(v.x0, 3), max(v.x0, 3) - 1, v.x1, v.x1 - 1, FLAUW)
    v.lijn(max(v.x0, 3), (max(v.x0, 3) - 1) / 2, v.x1, (v.x1 - 1) / 2, (225, 225, 220))
    for p, o, leg, rpt in DAT:
        if not (v.x0 <= p <= v.x1): continue
        if rpt:   v.stip(p, o, r + 1.1, ROOD)
        elif leg == -1: v.stip(p, o, r, BLAUW)
        else:     v.stip(p, o, r, ORANJE)
    v.tekst(v.x0 + (v.x1 - v.x0) * 0.03, v.y1 - (v.y1 - v.y0) * 0.05, 'ord10 p', C.ZWART, 2)

C.tweeluik('32V01_ordeperiode', teken, (0, 5020, 0, 5020), (0, 530, 0, 530),
           r_uit=1.3, r_in=3.0)
print('tijd', round(time.time() - t0, 1), 's')

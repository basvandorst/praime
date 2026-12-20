"""Ronde 18, idee 7: Goldbach-prior voor de puzzel.
Gegeven m = p·q (oneven semipriem): kandidaten a in [ceil(sqrt m), (m+9)/6]. Prior-gewicht G~(a) = HL-voorspelling van het aantal
Goldbach-splitsingen van 2a (alleen van a afhankelijk), maal masker mod 3 en 5 (a^2 - m moet kwadraatrest zijn). Rang van de ware a
onder de prior versus uniform (verwachte rang (K+1)/2) en versus Fermat-volgorde (rang d+1)."""
import math, random, time
t0 = time.time()
def primes(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(2, n + 1) if s[i]]
LIM = 10 ** 5
P = primes(LIM)
PS = set(P)
# kleinste priemfactor voor a tot LIM/6+10 (voor de singuliere reeks)
AMAX = LIM // 6 + 10
spf = list(range(AMAX + 1))
for p in P:
    if p * p > AMAX: break
    for k in range(p * p, AMAX + 1, p):
        if spf[k] == k: spf[k] = p
C2 = 0.6601618158
def sing(a):
    """∏_{ℓ|a, ℓ>2} (ℓ-1)/(ℓ-2)"""
    s = 1.0; n = a
    while n > 1:
        l = spf[n]
        while n % l == 0: n //= l
        if l > 2: s *= (l - 1) / (l - 2)
    return s
G = [0.0] * (AMAX + 1)
for a in range(4, AMAX + 1):
    G[a] = 2 * C2 * sing(a) * a / math.log(a) ** 2
QR = {l: {(x * x) % l for x in range(l)} for l in (3, 5)}
def masker_ok(a, m):
    return all(((a * a - m) % l) in QR[l] for l in (3, 5))
# semipriemen: alle tot 1e4 volledig, plus steekproef tot 1e5
odd = [p for p in P if p > 2]
semi = []
for i, p in enumerate(odd):
    if p * p > LIM: break
    for q in odd[i + 1:]:
        if p * q > LIM: break
        semi.append((p * q, p, q))
semi.sort()
vol = [s for s in semi if s[0] <= 10 ** 4]
random.seed(18)
steek = random.sample([s for s in semi if s[0] > 10 ** 4], 400)
def analyse(lijst, naam, out):
    bits_u, bits_f, bits_um, n = [], [], [], 0
    rp, ru, rf, rm = [], [], [], []
    for m, p, q in lijst:
        a_true = (p + q) // 2
        lo = math.isqrt(m - 1) + 1; hi = (m + 9) // 6
        K = hi - lo + 1
        # prior: masker * G~; rang = aantal kandidaten met hoger gewicht (+1); gelijke gewichten: kleinere a eerst
        w_true = G[a_true] if masker_ok(a_true, m) else 0.0
        assert w_true > 0
        rang = 1
        for a in range(lo, hi + 1):
            if a == a_true: continue
            if not masker_ok(a, m): continue
            w = G[a]
            if w > w_true or (w == w_true and a < a_true): rang += 1
        # alleen masker (uniform binnen masker), verwachte rang
        Km = sum(1 for a in range(lo, hi + 1) if masker_ok(a, m))
        rp.append(rang); ru.append((K + 1) / 2); rf.append(a_true - lo + 1); rm.append((Km + 1) / 2)
        bits_u.append(math.log2(((K + 1) / 2) / rang)); bits_f.append(math.log2((a_true - lo + 1) / rang)); bits_um.append(math.log2(((K + 1) / 2) / ((Km + 1) / 2)))
        n += 1
    med = lambda v: sorted(v)[len(v) // 2]
    out.append(f'{naam}: n = {n}')
    out.append(f'  gemiddelde rang: prior {sum(rp)/n:.1f}, uniform (K+1)/2 {sum(ru)/n:.1f}, alleen masker {sum(rm)/n:.1f}, Fermat-volgorde d+1 {sum(rf)/n:.1f}')
    out.append(f'  mediaan rang:    prior {med(rp)}, uniform {med(ru):.1f}, alleen masker {med(rm):.1f}, Fermat {med(rf)}')
    out.append(f'  bits t.o.v. uniform: prior {sum(bits_u)/n:.2f} (mediaan {med(bits_u):.2f}), alleen masker {sum(bits_um)/n:.2f}; prior t.o.v. Fermat-volgorde {sum(bits_f)/n:.2f} (mediaan {med(bits_f):.2f})')
    out.append(f'  fractie met prior-rang 1: {sum(1 for r in rp if r == 1)/n:.3f}; prior-rang ≤ 10: {sum(1 for r in rp if r <= 10)/n:.3f}; Fermat-rang 1 (d = 0): {sum(1 for r in rf if r == 1)/n:.3f}')
    return rp, ru
out = ['Ronde 18, idee 7: Goldbach-prior voor de puzzel (geen ontbinding; prior = HL-voorspelling G~(a) x masker mod 3,5)',
       'G~(a) = 2C2 * prod_{l|a,l>2} (l-1)/(l-2) * a/ln^2 a; kandidaten a in [ceil(sqrt m), (m+9)/6]; rang = positie van ware a op gewicht (hoogste eerst).']
analyse(vol, 'alle oneven semipriemen m <= 1e4', out)
analyse(steek, 'steekproef 400 semipriemen 1e4 < m <= 1e5', out)
# puzzelrijen
out.append('puzzelrijen:')
for m, p, q in [(15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)]:
    a_true = (p+q)//2; lo = math.isqrt(m-1)+1; hi = (m+9)//6
    kand = [a for a in range(lo, hi+1) if masker_ok(a, m)]
    kand.sort(key=lambda a: (-G[a], a)); rang = kand.index(a_true) + 1
    out.append(f'  m={m}: kandidaten {hi-lo+1}, na masker {len(kand)}, prior-rang van a={a_true}: {rang}, Fermat-rang {a_true-lo+1}')
# waarom: de ware a ligt meestal bovenin het interval (p klein)
pos = [((p+q)//2 - (math.isqrt(m-1)+1)) / max(1, (m+9)//6 - (math.isqrt(m-1)+1)) for m,p,q in vol]
out.append(f'positie van ware a in het interval (0 = Fermat-start, 1 = bovengrens), m <= 1e4: gemiddeld {sum(pos)/len(pos):.3f}, fractie > 0.5: {sum(1 for x in pos if x > .5)/len(pos):.3f}')
out.append(f'rekentijd {time.time()-t0:.1f} s')
open('results/r18_07.txt', 'w').write('\n'.join(out)); print('\n'.join(out))

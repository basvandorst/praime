"""Ronde 30.1: beeldanalyse van de eerste N oneven semipriemen (p<q) op volgorde in het (a,b)-raster, x=b, y=a.
Beelden results/beelden/18_*.png, metingen results/r30_01.txt. Zuivere Python."""
import sys, math, random, time
sys.path.insert(0, 'code')
from r19_common import Img
T0 = time.time()
LIM = 200000
spf = [0] * (LIM + 1)
for i in range(2, LIM + 1):
    if spf[i] == 0:
        for j in range(i, LIM + 1, i):
            if spf[j] == 0: spf[j] = i
SEMI = []
for m in range(9, LIM + 1, 2):
    p = spf[m]; q = m // p
    if q > p and spf[q] == q: SEMI.append(((p + q) // 2, (q - p) // 2, m, p, q))
PRIMES = [i for i in range(3, LIM + 1, 2) if spf[i] == i]
PSET = set(PRIMES)
out = []
def W(*a): out.append(' '.join(str(x) for x in a))

KLEUR = {3: (214, 39, 40), 5: (255, 127, 14), 7: (188, 189, 34), 11: (44, 160, 44), 13: (31, 119, 180)}
GRIJS = (120, 110, 150)
def kleur(p): return KLEUR.get(p, GRIJS)

def uitgezoomd(N, pad, maxpx=900, env=False):
    S = SEMI[:N]; mN = S[-1][2]
    amax = max(r[0] for r in S) + 2; bmax = max(r[1] for r in S) + 2
    sc = min(maxpx / amax, maxpx / bmax, 12.0)
    w, h = int(bmax * sc) + 24, int(amax * sc) + 24
    img = Img(w, h, (250, 249, 246))
    img.rect(18, 0, 19, h - 18, (120, 120, 120)); img.rect(18, h - 19, w, h - 18, (120, 120, 120))
    X = lambda b: 19 + int(b * sc); Y = lambda a: h - 19 - int(a * sc)
    if env:
        for xb in range(0, w - 20):
            b = xb / sc
            for mm, c in ((15, (0, 0, 0)), (mN, (200, 160, 0))):
                a = math.sqrt(mm + b * b); img.rect(19 + xb, Y(a) - 1, 20 + xb, Y(a) + 1, c)
            for p in (3, 5, 7): img.put(19 + xb, Y(b + p), (170, 170, 170))
    r = 1 if sc <= 2 else max(1, int(sc) // 3)
    for a, b, m, p, q in S:
        if sc <= 2: img.rect(X(b), Y(a), X(b) + 1, Y(a) + 1, kleur(p))
        else: img.disc(X(b) + sc / 2, Y(a) - sc / 2, r, kleur(p))
    img.text(24, 4, N, (0, 0, 0), 2)
    img.save(pad); return round(sc, 3), amax, bmax

def zoom(N, b0, b1, a0, a1, pad, cel=10, labels=False):
    S = [r for r in SEMI[:N] if b0 <= r[1] <= b1 and a0 <= r[0] <= a1]
    mN = SEMI[N - 1][2]
    nb, na = b1 - b0 + 1, a1 - a0 + 1
    w, h = nb * cel + 1, na * cel + 1
    img = Img(w, h, (250, 249, 246))
    # toegestane cellen mod 2, 3 (licht), hyperbool-hoorn (geel)
    for a in range(a0, a1 + 1):
        for b in range(b0, b1 + 1):
            x = (b - b0) * cel; y = (a1 - a) * cel
            inh = 15 <= a * a - b * b <= mN
            ok = (a + b) % 2 == 1 and ((a % 3 == 0) != (b % 3 == 0) or True)
            if inh: img.rect(x, y, x + cel, y + cel, (255, 246, 214))
            if inh and (a + b) % 2 == 1 and (a % 3 != b % 3 and (a + b) % 3 != 0 or a - b == 3 or a + b == 3):
                img.rect(x, y, x + cel, y + cel, (236, 232, 220))
    for i in range(nb + 1): img.rect(i * cel, 0, i * cel + 1, h, (210, 206, 198))
    for j in range(na + 1): img.rect(0, j * cel, w, j * cel + 1, (210, 206, 198))
    for p in (3, 5, 7, 11, 13):
        for b in range(b0, b1 + 1):
            a = b + p
            if a0 <= a <= a1:
                x = (b - b0) * cel; y = (a1 - a) * cel
                img.rect(x, y + cel // 2, x + cel, y + cel // 2 + 1, tuple(max(0, c - 40) for c in kleur(p)))
    for a, b, m, p, q in S:
        x = (b - b0) * cel + cel // 2; y = (a1 - a) * cel + cel // 2
        img.disc(x, y, cel // 2 - 1, kleur(p))
        if labels and cel >= 12 and m < 1000: img.text(x - 5, y - 2, m, (255, 255, 255), 1)
    img.save(pad); return len(S)

# ---------- beelden ----------
Ns = [100, 1000, 3000, 10000]
info = {}
for N in Ns:
    info[N] = uitgezoomd(N, f'results/beelden/18_uit_N{N}.png')
uitgezoomd(3000, 'results/beelden/18_hoorn_N3000.png', env=True)
N = 3000; mN = SEMI[N - 1][2]
z = {}
z['hoek'] = zoom(N, 0, 36, 4, 140, 'results/beelden/18_zoom_hoek.png', cel=8)
z['midden'] = zoom(N, 300, 345, 298, 350, 'results/beelden/18_zoom_midden.png', cel=10)
z['diag'] = zoom(N, 100, 140, 100, 178, 'results/beelden/18_zoom_diagonaal.png', cel=8)
z['kolom'] = zoom(N, 0, 88, 60, 90, 'results/beelden/18_zoom_kolom.png', cel=10)

# ---------- metingen ----------
W('# Ronde 30.1 beeldanalyse eerste N oneven semipriemen (p<q) op volgorde; x=b, y=a')
W('lijst tot', LIM, ':', len(SEMI), 'semipriemen; priemen', len(PRIMES))
for N in Ns:
    S = SEMI[:N]; mN = S[-1][2]
    ok = all(15 <= a * a - b * b <= mN and a * a - b * b == m for a, b, m, p, q in S)
    W(f'N={N}: m_N={mN}, a_max={max(r[0] for r in S)}, b_max={max(r[1] for r in S)}, q_max={max(r[4] for r in S)}, alle in hoorn={ok}, schaal px/cel={info[N][0]}')
W()
W('(b) aandeel stippen op de lijnen a-b = p (strepen langs de diagonaal), per N:')
for N in Ns:
    S = SEMI[:N]; tel = {}
    for r in S: tel[r[3]] = tel.get(r[3], 0) + 1
    W(f'N={N}:', ' '.join(f'p={p}:{tel.get(p,0)/N:.3f}' for p in (3, 5, 7, 11, 13)), f'p>=17:{sum(v for k,v in tel.items() if k>=17)/N:.3f}', f'(lijnen met >=1 stip: {len(tel)})')
W()
W('(c) verdeling over de breedte van de hoorn, N=3000: t=(a-a_laag)/(a_hoog-a_laag) met a_laag=sqrt(15+b^2), a_hoog=sqrt(m_N+b^2); 10 bakken (0=binnenrand/gebalanceerd? nee: t=0 is de hyperbool m=15, t=1 is m=m_N)')
S = SEMI[:3000]; mN = S[-1][2]
bak = [0] * 10
for a, b, m, p, q in S:
    lo = math.sqrt(15 + b * b); hi = math.sqrt(mN + b * b); t = (a - lo) / (hi - lo); bak[min(9, int(t * 10))] += 1
W('t-bakken:', bak, ' -> gelijkmatig zou 300 per bak zijn; t ~ (m-15)/(m_N-15) bij vaste b, dus dit is de verdeling van m binnen de hoorn')
W()
bb = [0] * 10; bmax = max(r[1] for r in S)
for a, b, m, p, q in S: bb[min(9, b * 10 // (bmax + 1))] += 1
W('b-bakken (10 gelijke stukken van 0..b_max=%d):' % bmax, bb)
kl = [0] * 10
for a, b, m, p, q in S: kl[min(9, int(10 * b / a))] += 1
W('b/a-bakken (0..1):', kl, ' b/a=(q-p)/(q+p); b/a>0.9 <=> q/p>19')
W()
W('(d) kolomtelling G(a) = aantal stippen met deze a (volledig voor a <= (m_N+9)/6 = %d), N=3000:' % ((mN + 9) // 6))
G = {}
for a, b, m, p, q in S: G[a] = G.get(a, 0) + 1
def gem(f): 
    xs = [G.get(a, 0) for a in range(20, 400) if f(a)]; return sum(xs) / len(xs)
W(f'gem G(a) a=20..399: 3|a {gem(lambda a: a%3==0):.2f}, 3 niet | a {gem(lambda a: a%3):.2f} (verhouding {gem(lambda a: a%3==0)/gem(lambda a: a%3):.2f}); 5|a {gem(lambda a: a%5==0):.2f} vs {gem(lambda a: a%5):.2f} ({gem(lambda a: a%5==0)/gem(lambda a: a%5):.2f})')
W('G(a) voor a=4..40:', [G.get(a, 0) for a in range(4, 41)])
viol2 = sum(1 for a, b, m, p, q in S if (a + b) % 2 == 0)
viol3 = sum(1 for a, b, m, p, q in S if (a % 3 == b % 3 or (a + b) % 3 == 0) and p != 3 and q != 3)
viol5 = sum(1 for a, b, m, p, q in S if (a % 5 == b % 5 or (a + b) % 5 == 0) and p != 5 and q != 5)
W(f'maskers: a+b even: {viol2}; a==+-b mod 3 zonder factor 3: {viol3}; a==+-b mod 5 zonder factor 5: {viol5} (alle 0 = de regels zijn exact)')
W()
W('(e) ruiten: stip op (a,b) en (a+1,b+1) <=> q en q+2 beide priem (zelfde p); (a+1,b-1) <=> p en p+2 priem (zelfde q)')
pos = set((a, b) for a, b, m, p, q in S)
r1 = sum(1 for a, b in pos if (a + 1, b + 1) in pos); r2 = sum(1 for a, b in pos if (a + 1, b - 1) in pos)
W(f'N=3000: (1,+1)-paren {r1}, (1,-1)-paren {r2}; tweelingpriemparen q,q+2 onder alle q: ', sum(1 for q in set(r[4] for r in S) if q + 2 in PSET))
W()
W('(f) omhullenden, N=3000: onderrand per b = a_min(b) (verwacht b+3 = de p=3-lijn), bovenrand a_max(b) tegen floor(sqrt(m_N+b^2)):')
kol = {}
for a, b, m, p, q in S: kol.setdefault(b, []).append(a)
raak_o = sum(1 for b, L in kol.items() if min(L) == b + 3); raak_b = sum(1 for b, L in kol.items() if math.floor(math.sqrt(mN + b * b)) - max(L) <= 1)
W(f'b-waarden met stippen: {len(kol)} van {bmax+1}; onderrand = b+3 bij {raak_o} ({raak_o/len(kol):.2f}); bovenrand binnen 1 van sqrt(m_N+b^2) bij {raak_b} ({raak_b/len(kol):.2f})')
W('lege b-rijen (geen stip) komen van b waarvoor geen p=3..  met (b+p)^2-b^2 = p(2b+p) <= m_N en 2b+p priem: aantal lege b <= b_max:', bmax + 1 - len(kol))
W('b=0 bestaat niet (p<q); de kleinste b is 1 (tweelingpriemen p,q=p+2): aantal b=1-stippen', sum(1 for r in S if r[1] == 1))
W()
# (g) nulmodel: wiel-Cramer "priemen" coprime met 30, echte priemen <= 30
W('(g) nulmodel: wiel-Cramer (coprime met 30, kans 3.75/ln n, echte priemen <= 30), zelfde constructie eerste N=3000 op volgorde; 5 trekkingen')
def cramer_semis(seed, N):
    rnd = random.Random(seed); P = [p for p in PRIMES if p <= 30]
    n = 31
    while len(P) < 6000:
        if math.gcd(n, 30) == 1 and rnd.random() < 3.75 / math.log(n): P.append(n)
        n += 2
    Pset = set(P); prods = []
    for i, p in enumerate(P):
        if p * p > LIM: break
        for q in P[i+1:]:
            if p * q > LIM: break
            prods.append(((p + q) // 2, (q - p) // 2, p * q, p, q))
    prods.sort(key=lambda r: r[2]); return prods[:N], Pset
stat = []
for seed in range(5):
    C, Pset = cramer_semis(seed, 3000)
    tel = {}
    for r in C: tel[r[3]] = tel.get(r[3], 0) + 1
    Gc = {}
    for a, b, m, p, q in C: Gc[a] = Gc.get(a, 0) + 1
    g3 = sum(Gc.get(a, 0) for a in range(20, 400) if a % 3 == 0) / len(range(20, 400, 3)); gn = sum(Gc.get(a, 0) for a in range(20, 400) if a % 3) / (380 - len(range(20, 400, 3)))
    posc = set((a, b) for a, b, m, p, q in C)
    rc = sum(1 for a, b in posc if (a + 1, b + 1) in posc) + sum(1 for a, b in posc if (a + 1, b - 1) in posc)
    klc = [0] * 10
    for a, b, m, p, q in C: klc[min(9, int(10 * b / a))] += 1
    stat.append((C[-1][2], tel.get(3, 0) / 3000, tel.get(5, 0) / 3000, tel.get(7, 0) / 3000, g3 / gn, rc, klc))
W('echt N=3000: m_N=%d, p=3 %.3f, p=5 %.3f, p=7 %.3f, G(3|a)/G(overig) %.2f, ruiten %d, b/a-bakken %s' % (mN, sum(1 for r in S if r[3]==3)/3000, sum(1 for r in S if r[3]==5)/3000, sum(1 for r in S if r[3]==7)/3000, gem(lambda a: a%3==0)/gem(lambda a: a%3), r1 + r2, kl))
for s_ in stat: W('cramer: m_N=%d, p=3 %.3f, p=5 %.3f, p=7 %.3f, G(3|a)/G(overig) %.2f, ruiten %d, b/a-bakken %s' % s_)
W()
W('(h) hoorn (eerste N op volgorde) versus driehoek (alle paren van priemen < 1000, 13861 stippen): de driehoek is p<q<1000, dus a+b<1000 en a-b>=3: een driehoek met rechte randen;')
W('    de hoorn is 15 <= a^2-b^2 <= m_N: twee hyperbolen, breedte ~ m_N/(2b) -> smaller naarmate b groeit; alle lokale regels (dambord, mod 3, mod 5, ruiten, p-lijnen) zijn in beide identiek omdat ze alleen van p en q afhangen.')
hoek = [r for r in S if r[1] <= 10]; W(f'    N=3000: stippen met b<=10 (gebalanceerd, q/p < ~1.2): {len(hoek)} van 3000; met b/a > 0.9 (q/p > 19): {sum(1 for r in S if r[1]/r[0] > 0.9)}; p=3-lijn alleen: {sum(1 for r in S if r[3]==3)}')
W(f'tijd {time.time()-T0:.1f} s')
open('results/r30_01.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))

# ---------- hoekbeelden: alleen b <= 160, a <= 220, zelfde schaal voor elke N (de rest is de diagonale streep) ----------
def hoek(N, pad, B=160, A=220, sc=4):
    S = [r for r in SEMI[:N] if r[1] <= B and r[0] <= A]; mN = SEMI[N - 1][2]
    w, h = B * sc + 24, A * sc + 24
    img = Img(w, h, (250, 249, 246))
    X = lambda b: 19 + int(b * sc); Y = lambda a: h - 19 - int(a * sc)
    for xb in range(0, B * sc):
        b = xb / sc
        for mm, c in ((15, (0, 0, 0)), (mN, (200, 160, 0))):
            a = math.sqrt(mm + b * b)
            if a <= A: img.rect(19 + xb, Y(a) - 1, 20 + xb, Y(a) + 1, c)
    img.rect(18, 0, 19, h - 18, (120, 120, 120)); img.rect(18, h - 19, w, h - 18, (120, 120, 120))
    for a, b, m, p, q in S: img.disc(X(b) + sc / 2, Y(a) - sc / 2, 1, kleur(p))
    img.text(24, 4, N, (0, 0, 0), 2)
    img.save(pad); return len(S)
extra = []
for N in Ns:
    k = hoek(N, f'results/beelden/18_hoek_N{N}.png')
    extra.append(f'hoek b<=160,a<=220 bij N={N}: {k} van {N} stippen zichtbaar ({k/N:.2f}); m_N={SEMI[N-1][2]}, sqrt(m_N)={math.sqrt(SEMI[N-1][2]):.0f}')
open('results/r30_01.txt', 'a').write('\n(i) hoekbeelden 18_hoek_N*.png (x=b<=160, y=a<=220, 4 px per cel):\n' + '\n'.join(extra) + '\n')
print('\n'.join(extra))

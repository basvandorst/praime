"""32-10 gatenkubus: drie opeenvolgende priemgaten (h1,h2,h3), elk in {2,4,...,18}, als 9 sneden van een 9x9x9-kubus.
Elke snede (vaste h3) is een 9x9-raster h1 (rij) x h2 (kolom); cel gekleurd naar data/onafhankelijk-model
(blauw tekort, rood overschot), de mod-3-verboden cellen (het 4-tupel {0,h1,h1+h2,h1+h2+h3} dekt alle resten mod 3)
zwart = de nulvlakken die de structuur van de kubus zijn. in: de drukste snede (h3=6) uitvergroot met de telling per cel.
Theorie: Hardy-Littlewood k-tupel-wet voor opeenvolgende gaten; repo STUDY (kubus 729 cellen, chi2/dof 0.99-1.09 t.o.v.
de volle HL-wet). Meting: chi2/dof van data t.o.v. onafhankelijk en t.o.v. een keten(Markov)-model. Zuivere Python."""
import math, time, sys, collections
sys.path.insert(0, 'code'); import r31_common as C
from r14_common import priemen
t0 = time.time()
P = priemen(10**7)
G = [P[i + 1] - P[i] for i in range(len(P) - 1)]
vals = list(range(2, 19, 2)); idx = set(vals)
joint = collections.Counter(); pair = collections.Counter(); single = collections.Counter(); trip = 0
for i in range(len(G) - 2):
    a, b, c = G[i], G[i + 1], G[i + 2]
    if a in idx and b in idx and c in idx:
        joint[(a, b, c)] += 1; trip += 1
        pair[(a, b)] += 1; pair[(b, c)] += 1; single[a] += 1; single[b] += 1; single[c] += 1
NS = sum(single.values()); pg = {v: single[v] / NS for v in vals}
rowsum = collections.Counter()
for (a, b), n in pair.items(): rowsum[a] += n
def cond(a, b): return pair.get((a, b), 0) / rowsum[a] if rowsum[a] else 0.0
def admiss3(a, b, c): return len({0, a % 3, (a + b) % 3, (a + b + c) % 3}) < 3

chi_i = chi_c = 0.0; dof = 0; nulls = 0; nullzero = 0; nullnonzero = []
for a in vals:
    for b in vals:
        for c in vals:
            o = joint.get((a, b, c), 0)
            if not admiss3(a, b, c):
                nulls += 1
                if o == 0: nullzero += 1
                else: nullnonzero.append(((a, b, c), o))
                continue
            ei = trip * pg[a] * pg[b] * pg[c]; ec = trip * pg[a] * cond(a, b) * cond(b, c)
            if ei > 5 and ec > 5:
                chi_i += (o - ei) ** 2 / ei; chi_c += (o - ec) ** 2 / ec; dof += 1
print(f'triples (alle gaten in 2..18): {trip}')
print(f'mod3-verboden cellen: {nulls}, leeg in data: {nullzero}; niet-leeg: {nullnonzero}')
print(f'chi2/dof t.o.v. onafhankelijk: {chi_i/dof:.2f}; t.o.v. keten(Markov): {chi_c/dof:.2f} (dof={dof})')

def dcol(r):
    if r <= 0: return (235, 235, 230)
    t = max(-1.6, min(1.6, math.log2(r))) / 1.6
    if t < 0:
        f = -t; a = (245, 245, 240); b = (31, 119, 180)
    else:
        f = t; a = (245, 245, 240); b = (200, 30, 35)
    return tuple(int(a[i] + f * (b[i] - a[i])) for i in range(3))
NUL = (25, 25, 32)

# uit: 9 sneden in 3x3, elk 9x9 cellen, kleur data/onafhankelijk
img = C.Img(900, 900)
M = 14; gap = 8; sw = (900 - 2 * M - 2 * gap) // 3; cw = sw // 9
for si, h3 in enumerate(vals):
    col = si % 3; row = si // 3
    ox = M + col * (sw + gap); oy = M + row * (sw + gap)
    img.rect(ox - 2, oy - 2, ox + 9 * cw + 2, oy + 9 * cw + 2, (200, 200, 198))
    for ri, h1 in enumerate(vals):
        for ci, h2 in enumerate(vals):
            X = ox + ci * cw; Y = oy + ri * cw
            if not admiss3(h1, h2, h3):
                img.rect(X, Y, X + cw - 1, Y + cw - 1, NUL)
            else:
                e = trip * pg[h1] * pg[h2] * pg[h3]; o = joint.get((h1, h2, h3), 0)
                img.rect(X, Y, X + cw - 1, Y + cw - 1, dcol(o / e if e > 0 else 0))
    img.text(ox + 2, oy + 2, str(h3), (20, 20, 20), 2)      # snede-label = h3
# rood kader om de h3=6 snede (si=2 -> col 2, row 0)
si = vals.index(6); col = si % 3; row = si // 3
ox = M + col * (sw + gap); oy = M + row * (sw + gap)
img.rect(ox - 3, oy - 3, ox + 9 * cw + 3, oy - 2, (200, 40, 40)); img.rect(ox - 3, oy + 9 * cw + 2, ox + 9 * cw + 3, oy + 9 * cw + 3, (200, 40, 40))
img.rect(ox - 3, oy - 3, ox - 2, oy + 9 * cw + 3, (200, 40, 40)); img.rect(ox + 9 * cw + 2, oy - 3, ox + 9 * cw + 3, oy + 9 * cw + 3, (200, 40, 40))
img.save(C.OUT + '3210_gatenkubus_uit.png')

# in: snede h3=6 uitvergroot met telling per cel
img = C.Img(900, 900)
h3 = 6; cw = 92; ox = 50; oy = 40
for ri, h1 in enumerate(vals):
    for ci, h2 in enumerate(vals):
        X = ox + ci * cw; Y = oy + ri * cw; o = joint.get((h1, h2, h3), 0)
        if not admiss3(h1, h2, h3):
            img.rect(X, Y, X + cw - 1, Y + cw - 1, NUL)
        else:
            e = trip * pg[h1] * pg[h2] * pg[h3]
            img.rect(X, Y, X + cw - 1, Y + cw - 1, dcol(o / e if e > 0 else 0))
            img.text(X + 6, Y + cw // 2 - 4, str(o), (20, 20, 20), 2)
    img.text(ox - 22, oy + ri * cw + cw // 2 - 4, str(h1), C.KLEUR[3], 2)   # rij = h1
for ci, h2 in enumerate(vals): img.text(ox + ci * cw + cw // 2 - 4, oy - 20, str(h2), C.KLEUR[13], 2)  # kol = h2
img.save(C.OUT + '3210_gatenkubus_in.png')
print('tijd', round(time.time() - t0, 1), 's')

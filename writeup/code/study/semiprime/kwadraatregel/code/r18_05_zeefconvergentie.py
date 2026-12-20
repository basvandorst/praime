"""Ronde 18, idee 5: zeefconvergentie. Masker: a+b oneven en voor ℓ in {3,5,7,11,13}: a ≢ ±b (mod ℓ) tenzij ℓ = p (ℓ | m).
Bezettingsgraad = stippen / toegestane cellen, gebied a ≤ 450 (volledig: q ≤ 2a−3 < 900 < 1000), als functie van ℓ_max en per a-band."""
import json, math, time
t0 = time.time()
D = json.load(open('results/lijst_13861.json'))['rows']
A_MAX = 450
dots = {(r[0], r[1]) for r in D if r[0] <= A_MAX}
LS = [3, 5, 7, 11, 13]

def toegestaan(a, b, lmax):
    if (a + b) % 2 == 0: return False
    p = a - b
    if p < 3: return False
    for l in LS:
        if l > lmax: break
        if p == l or a + b == l: continue       # ℓ | m toegestaan alleen als ℓ = p of ℓ = q
        if (a - b) % l == 0 or (a + b) % l == 0: return False
    return True

uit = []
uit.append('Ronde 18, idee 5: zeefconvergentie (gebied a <= %d, b >= 1, a-b >= 3)' % A_MAX)
uit.append('%-8s %10s %8s %10s %12s %12s' % ('l_max', 'cellen', 'stippen', 'bezetting', 'celfractie', 'theorie ½∏((ℓ−1)/ℓ)²'))
alle = [(a, b) for a in range(4, A_MAX + 1) for b in range(1, a - 2)]
n_tot = len(alle)
for lmax in [1, 3, 5, 7, 11, 13]:
    cellen = sum(1 for a, b in alle if toegestaan(a, b, lmax))
    st = sum(1 for a, b in alle if toegestaan(a, b, lmax) and (a, b) in dots)
    th = 0.5                                   # a+b oneven; per ℓ: fractie paren met a ≢ ±b (mod ℓ) = ((ℓ-1)/ℓ)²
    for l in LS:
        if l <= lmax: th *= ((l - 1) / l) ** 2
    uit.append('%-8s %10d %8d %10.4f %12.4f %12.4f' % (lmax if lmax > 1 else '2', cellen, st, st / cellen, cellen / n_tot, th))
uit.append('alle cellen: %d, alle stippen: %d (stippen die het masker mod 13 niet halen: %d)' %
           (n_tot, len(dots), sum(1 for a, b in dots if not toegestaan(a, b, 13))))
# per a-band, masker mod 13
uit.append('\nbezetting toegestane cellen (masker t/m 13) per a-band, vergeleken met C/ln^2(a):')
banden = [(4, 50), (51, 100), (101, 150), (151, 200), (201, 250), (251, 300), (301, 350), (351, 400), (401, 450)]
rows = []
for lo, hi in banden:
    cel = sum(1 for a, b in alle if lo <= a <= hi and toegestaan(a, b, 13))
    st = sum(1 for a, b in alle if lo <= a <= hi and toegestaan(a, b, 13) and (a, b) in dots)
    am = (lo + hi) / 2
    rows.append((am, st / cel, cel, st))
# fit C via kleinste kwadraten op bezetting = C / ln^2(a) (zonder de eerste band, die is te klein)
C = sum(r[1] * (1 / math.log(r[0]) ** 2) for r in rows[1:]) / sum((1 / math.log(r[0]) ** 2) ** 2 for r in rows[1:])
# alternatief: bezetting = C2 / (ln a)^gamma, fit gamma via log-log
xs = [math.log(math.log(r[0])) for r in rows[1:]]; ys = [math.log(r[1]) for r in rows[1:]]
n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
gamma = -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
uit.append('%-10s %8s %8s %10s %12s %8s' % ('a-band', 'cellen', 'stippen', 'bezetting', 'C/ln^2 a', 'ratio'))
for am, bez, cel, st in rows:
    uit.append('%-10s %8d %8d %10.4f %12.4f %8.3f' % ('%d-%d' % (am - 24.5 if am > 30 else 4, am + 24.5 if am > 30 else 50), cel, st, bez, C / math.log(am) ** 2, bez / (C / math.log(am) ** 2)))
uit.append('fit C = %.3f (bezetting ~ C/ln^2 a, banden vanaf a=51); vrije exponent: bezetting ~ 1/(ln a)^%.2f' % (C, gamma))
uit.append('tijd %.1f s' % (time.time() - t0))
open('results/r18_05.txt', 'w').write('\n'.join(uit)); print('\n'.join(uit))

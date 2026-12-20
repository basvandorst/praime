"""Ronde 18, idee 3: DFT van de Goldbach-kolomtelling G(a) (a <= 450, volledig in het veld).
G(a) = aantal stippen in kolom a = aantal splitsingen 2a = p + q, p < q oneven priem."""
import json, cmath, math, collections, time
t0 = time.time()
D = json.load(open('results/lijst_13861.json'))['rows']
A = 422   # a = 3..422 geeft n = 420 = 4·3·5·7, zodat 1/3, 1/5, 1/7 exacte DFT-bins zijn (geen lekkage)
G = [0] * (A + 1)
for r in D:
    if r[0] <= A: G[r[0]] += 1
# trend verwijderen: deel door HL-hoofdterm a/ln^2 a (a>=3) zodat alleen de restklasse-modulatie overblijft
y = []
for a in range(3, A + 1):
    y.append(G[a] / (a / math.log(a) ** 2))
n = len(y); mean = sum(y) / n
y = [v - mean for v in y]
# DFT (n = 448, direct O(n^2) is prima)
F = []
for k in range(n // 2 + 1):
    s = sum(y[j] * cmath.exp(-2j * math.pi * k * j / n) for j in range(n))
    F.append(abs(s) / n)
freqs = [(F[k], k / n) for k in range(1, n // 2 + 1)]
top = sorted(freqs, reverse=True)[:12]
out = ['Ronde 18, idee 3: DFT van G(a)/(a/ln²a), a = 3..422 (n = %d = 4·3·5·7, exacte bins voor 1/3, 1/5, 1/7), gemiddelde verwijderd' % n,
       'top-12 pieken (amplitude, frequentie, periode):']
for amp, f in top:
    out.append('  %.4f  f = %.4f  periode = %.2f' % (amp, f, 1 / f))
# verwachte pieken: 1/3, 1/5, 1/7, 1/11 en combinaties (2/15 = 1/3-1/5 ...); amplitude-verhouding vs 1/(l-2)
def amp_at(f):  # dichtstbijzijnde bin
    k = round(f * n); return F[k], k / n
out.append('')
out.append('amplitude op f = 1/ℓ versus 1/(ℓ−2):')
ref, _ = amp_at(1 / 3)
for l in (3, 5, 7, 11, 13):
    amp, fb = amp_at(1 / l)
    out.append('  ℓ = %2d: amp %.4f (bin f = %.4f)  amp/amp₃ = %.3f   (1/(ℓ−2))/(1/1) = %.3f' % (l, amp, fb, amp / ref, 1 / (l - 2)))
# theorie: HL-factor voor kolom a is prod_{l|a, l>2} (l-1)/(l-2); modulatie mod l is (l-1)/(l-2) op 1 van l kolommen, dus
# fourier-amplitude ~ (1/(l-2))/l * (1/l) ... bereken exact: periodieke functie h_l(a) = (l-1)/(l-2) als l|a, anders 1; DFT-amplitude bij 1/l = (1/(l-2))/l
out.append('')
out.append('theorie (HL-factor per ℓ): h_ℓ(a) = (ℓ−1)/(ℓ−2) als ℓ|a, anders 1; relatieve DFT-amplitude bij elke k/ℓ = (1/(ℓ(ℓ−2)))/(1+1/(ℓ(ℓ−2))) = 1/(ℓ−1)²:')
for l in (3, 5, 7, 11, 13):
    amp, _ = amp_at(1 / l)
    th = 1 / (l - 1) ** 2
    out.append('  ℓ = %2d: gemeten/gem %.4f   theorie 1/(ℓ−1)² = %.4f   verhouding %.2f' % (l, amp / mean, th, amp / mean / th))
out.append('harmonischen (indicator ℓ|a heeft gelijke amplitude op alle k/ℓ): 1/7, 2/7, 3/7 = %.4f, %.4f, %.4f; 1/5, 2/5 = %.4f, %.4f' % (amp_at(1/7)[0], amp_at(2/7)[0], amp_at(3/7)[0], amp_at(1/5)[0], amp_at(2/5)[0]))
sd = (sum(v * v for v in y) / n) ** 0.5 / n ** 0.5
out.append('ruisniveau per bin (σ ≈ std(y)/√n): %.4f → 1/3 is %.0fσ, 1/5 %.1fσ, 1/7 %.1fσ, 1/11 %.1fσ' % (sd, amp_at(1/3)[0]/sd, amp_at(1/5)[0]/sd, amp_at(1/7)[0]/sd, amp_at(1/11)[0]/sd))
# controle: random permutatie van G geeft geen piek
import random
random.seed(1)
yp = y[:]; random.shuffle(yp)
Fp = max(abs(sum(yp[j] * cmath.exp(-2j * math.pi * k * j / n) for j in range(n))) / n for k in range(1, n // 2 + 1))
out.append('')
out.append('controle: grootste piek na willekeurige permutatie van G: %.4f (echte piek bij 1/3: %.4f)' % (Fp, ref))
out.append('rekentijd %.1f s' % (time.time() - t0))
open('results/r18_03.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))

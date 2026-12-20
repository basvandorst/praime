"""Ronde 24, idee 10: klasse 0 en de banden van de tweede-orde-komeet. Draait code/r24_10_klasse0 (C-zeef tot 5·10⁹) voor het aandeel f₀(ℓ, x) van oneven semipriemen ≡ 0 (mod ℓ),
leidt de bandverhouding van R(2n) (22.9) af uit f₀: met f₁ = f₂ = (1 − f₀)/2 is h₀ = 3(f₀² + 2f₁f₂), h₁ = h₂ = 3(2f₀f₁ + f₁²), dus h₀/h₁ = (f₀² + 2f²)/(2f₀f + f²) → 2 als f₀ → 0.
Vergelijkt met gemeten banden bij 3·10⁵ (21.8) en 10⁷ (22.9) en extrapoleert naar 10³⁰, 10¹⁰⁰ met de gefitte c in f₀ = 1/(ℓ(ln ln x + c))."""
import os, sys, subprocess, time, math, re
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
txt = subprocess.run(['./code/r24_10_klasse0', '5000000000'], capture_output=True, text=True).stdout
P("# Ronde 24 idee 10: klasse 0 (ℓ | m) onder oneven semipriemen p<q, C-zeef tot 5·10⁹ (code/r24_10_klasse0.c); daaruit de banden van de tweede-orde-komeet R(2n) mod ℓ")
P(txt.strip())
rows = []
for line in txt.split('\n'):
    m = re.match(r'x=(\d+)\s+S=(\d+)', line)
    if m:
        x = int(m[1]); S = int(m[2]); f = {int(a): (float(b), float(c), float(d)) for a, b, c, d in re.findall(r'l=(\d): ([\d.]+)\s+([\d.]+)\s+c=([+-][\d.]+)', line)}
        rows.append((x, S, f))
# controle bij 3e5 met Python (semipriemen)
from r19_common import semipriemen
S3 = semipriemen(300000); f0 = sum(1 for m, p, q in S3 if m % 3 == 0) / len(S3)
P(f"\ncontrole 3·10⁵ in Python: {len(S3)} semipriemen, aandeel 3 | m = {f0:.5f}; mod-3-klassen 1 en 2: {sum(1 for m,p,q in S3 if m%3==1)/len(S3):.4f} / {sum(1 for m,p,q in S3 if m%3==2)/len(S3):.4f} (symmetrisch)")
def band(f0, l=3):
    f = (1 - f0) / (l - 1)
    h = [0.0] * l; fr = [f0] + [f] * (l - 1)
    for a in range(l):
        for b in range(l): h[(a + b) % l] += l * fr[a] * fr[b]
    return h
P(f"\nBandverhouding R(2n ≡ 0 mod 3)/R(2n ≢ 0): uit f₀: (f₀² + 2f²)/(2f₀f + f²) met f = (1−f₀)/2")
P(f"{'x':>14} {'f₀(3)':>8} {'h₀':>7} {'h₁':>7} {'h₀/h₁':>7}   {'f₀(5)':>8} {'max/min mod 5':>13}   {'f₀(7)':>8} {'max/min mod 7':>13}")
for x, S, f in rows:
    h3 = band(f[3][0], 3); h5 = band(f[5][0], 5); h7 = band(f[7][0], 7)
    P(f"{x:>14} {f[3][0]:>8.4f} {h3[0]:>7.3f} {h3[1]:>7.3f} {h3[0]/h3[1]:>7.3f}   {f[5][0]:>8.4f} {max(h5)/min(h5):>13.3f}   {f[7][0]:>8.4f} {max(h7)/min(h7):>13.3f}")
P("gemeten: 21.8 bij 3·10⁵ banden mod 3 1,10 : 0,95 : 0,95 (verhouding 1,16); 22.9 bij 5–10·10⁶ 1,143 : 0,929 (1,231), mod 5 max/min 1,085, mod 7 1,050")
# fit c per l over x >= 1e7 en extrapolatie
P("\nExtrapolatie met f₀ = 1/(ℓ(ln ln x + c)), c gemiddeld over x ≥ 10⁷:")
for l in (3, 5, 7):
    cs = [f[l][2] for x, S, f in rows if x >= 10**7]; c = sum(cs) / len(cs)
    line = f"  ℓ = {l}: c = {c:+.3f} (spreiding {min(cs):+.3f} … {max(cs):+.3f});"
    for ex in (10, 20, 30, 50, 100, 1000):
        f0x = 1 / (l * (math.log(ex * math.log(10)) + c)); h = band(f0x, l)
        line += f"  10^{ex}: f₀ = {f0x:.4f}, max/min = {max(h)/min(h):.3f};"
    P(line + f"  limiet f₀ → 0: max/min → {max(band(0.0, l))/min(band(0.0, l)):.3f} (= Goldbach-factor ℓ/(ℓ−1)... voor ℓ = 3: 2)")
P("\nLezing. 22.9 noemde de komeet 'zonder eigen singuliere reeks'; dat klopt alleen bij eindige x: de banden zijn exact de klassenfracties, maar klasse 0 (ℓ·q) heeft aandeel")
P("≈ 1/(ℓ ln ln x) en sterft uit als ln ln x. In de limiet mijden semipriemen klasse 0 net als priemen en verschijnt de Goldbach-singuliere-reeks (factor 2 voor 3 | n) alsnog —")
P("maar pas rond 10^1000 is f₀(3) onder 0,05. De komeet wordt dus niet vlak maar langzaam scherper: verhouding 1,16 (3·10⁵) → 1,23 (10⁷) → ≈ 1,5 (10³⁰) → 2 (∞).")
P("Bekende theorie: Landau (aantal semipriemen ~ x ln ln x/ln x) en de Goldbach-singuliere-reeks; nieuw is de kwantitatieve koppeling klasse-0-aandeel ↔ bandverhouding.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r24_10.txt', 'w').write('\n'.join(out) + '\n')

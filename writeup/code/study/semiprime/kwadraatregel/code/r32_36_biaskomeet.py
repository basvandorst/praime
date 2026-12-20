"""32-36 Chebyshev-bias in de komeet: de Goldbach-komeet r(n) en de priem+priemkwadraat-telling S(n).
r(n) = #{p+q=n, p≤q priem} (de komeet, even n ≤ 2·10⁵), gekleurd naar n mod 12. S(n) = #{s≥5 priem: n−s²
priem}: omdat s ≥ 5 priem ⇒ s² ≡ 1 (mod 24), ligt n−s² in één restklasse, dus S(n) = 0 zodra n ≡ 4 of 10
(mod 12) (dan is n−s² deelbaar door 3). Dat is de scherpe klassebias. De repo ontbindt de Chebyshev-bias van de
komeet als Δ = Δ_Π − S en vindt dat S ~93% ervan draagt; hier tonen we de komeet en S met hun eigen mod-12-bias
(de volledige Δ_Π-ontbinding is vereenvoudigd). Bateman–Horn / Chebyshev-bias (Rubinstein–Sarnak 1994)."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); N = 200000
z = C.zeef(N); pr = [i for i in range(2, N + 1) if z[i]]
r = [0] * (N + 1)
for i, p in enumerate(pr):
    if 2 * p > N: break
    for q in pr[i:]:
        ssum = p + q
        if ssum > N: break
        r[ssum] += 1
sp = [p for p in pr if p >= 5 and p * p <= N]
S = [0] * (N + 1)
for n in range(4, N + 1, 2):
    c = 0
    for s in sp:
        d = n - s * s
        if d < 2: break
        if z[d]: c += 1
    S[n] = c
# ---- controlemeting ----
band = {}
for c in (0, 2, 4):
    v = [r[n] for n in range(6, N + 1, 2) if n % 6 == c]; band[c] = sum(v) / len(v)
print(f'komeet-banden (gem. r): n≡0 mod6 {band[0]:.0f} ; n≡2 {band[2]:.0f} ; n≡4 {band[4]:.0f} → verhouding {band[0]/band[2]:.2f} (≈2)')
for c in range(0, 12, 2):
    v = [S[n] for n in range(12, N + 1, 2) if n % 12 == c]
    print(f'  n≡{c:2d} mod12: gem. S = {sum(v)/len(v):.2f}')
print('→ S(n) = 0 voor n ≡ 4,10 (mod 12): de priemkwadraat-bias (s²≡1 mod 24)')

# ---- beeld ----
KL = {0: (214, 39, 40), 6: (255, 140, 0), 2: (31, 119, 180), 8: (23, 190, 207), 4: (44, 160, 44), 10: (160, 160, 40)}
def komeetpaneel(img, box, n0, n1, rmax, nstap, pt=0.6):
    A = Paneel(img, *box, n0, n1, 0, rmax); A.xas(nstap, label=True); A.yas(rmax / 5)
    for n in range(max(6, n0 + (n0 % 2)), min(n1, N) + 1, 2):
        if r[n] <= rmax: A.stip(n, r[n], pt, KL[n % 12])
    A.rand(); return A
def Spaneel(img, box, n0, n1, smax, nstap, pt=0.6):
    A = Paneel(img, *box, n0, n1, 0, smax); A.xas(nstap, label=True); A.yas(smax / 5)
    for n in range(max(4, n0 + (n0 % 2)), min(n1, N) + 1, 2):
        if S[n] <= smax: A.stip(n, S[n], pt, KL[n % 12])
    A.rand(); return A

img = C.Img(900, 900)
rmax = max(r[n] for n in range(6, N + 1, 2)) * 1.02
smax = max(S) * 1.05
A = komeetpaneel(img, (60, 20, 880, 470), 0, N, rmax, 50000); A.kader(40000, 60000, 0, rmax)
B = Spaneel(img, (60, 500, 880, 880), 0, N, smax, 50000); B.kader(40000, 60000, 0, smax)
img.save(C.OUT + '3236_biaskomeet_uit.png')

img = C.Img(900, 900)
A = komeetpaneel(img, (60, 20, 880, 470), 40000, 60000, rmax, 5000, pt=1.2)
B = Spaneel(img, (60, 500, 880, 880), 40000, 60000, smax, 5000, pt=1.4)
img.save(C.OUT + '3236_biaskomeet_in.png')
print('tijd', round(time.time() - t0, 1), 's')

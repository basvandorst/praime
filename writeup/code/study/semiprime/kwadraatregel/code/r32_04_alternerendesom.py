"""32-04 alternerende som AS(p_n) = p_n - p_(n-1) + ... ± 2. Repo (FACTS 9831, eigen): |2AS(p_n) - p_n| < 8 sqrt(p_n) voor n >= 1000.
W_n = 2AS_n - p_n voldoet aan W_n + W_(n-1) = g_(n-1), dus V_n = (-1)^n W_n is een wandeling met stappen ±g: V_n = V_(n-1) + (-1)^n g_(n-1).
Uit: V_n (en dus |W_n|) tegen n tot pi(10^7) met de envelop ±8 sqrt(p_n); in: W_n zelf voor de eerste 200 priemen (zigzag).
Meting: max |W_n|/sqrt(p_n) voor n >= 1000 en de rms van W/sqrt(p) per decade (groeit die als sqrt(ln p)?). Zuivere Python."""
import math, time, sys
sys.path.insert(0, 'code'); import r31_common as C
from r31_paneel import Paneel
from r14_common import priemen
t0 = time.time()
P = priemen(10**7); n = len(P)
W = [0] * n; AS = 0
for i, p in enumerate(P):
    AS = p - AS; W[i] = 2 * AS - p
assert all(W[i] + W[i - 1] == P[i] - P[i - 1] for i in range(1, 2000))
V = [((-1) ** (i + 1)) * W[i] for i in range(n)]            # teken zo dat V dezelfde kant op begint als W
mx = max((abs(W[i]) / math.sqrt(P[i]), i) for i in range(1000, n))
print(f'pi(10^7) = {n}; max |W_n|/sqrt(p_n) voor n >= 1000: {mx[0]:.3f} bij n = {mx[1]} (p = {P[mx[1]]}, W = {W[mx[1]]})')
for d in range(3, 8):
    I = [i for i in range(n) if 10 ** (d - 1) <= P[i] < 10 ** d]
    rms = math.sqrt(sum(W[i] ** 2 / P[i] for i in I) / len(I)); m2 = max(abs(W[i]) / math.sqrt(P[i]) for i in I)
    lp = math.log(10 ** (d - 0.5))
    print(f'  p in [1e{d-1}, 1e{d}): rms W/sqrt(p) = {rms:.3f}, max = {m2:.3f}, sqrt(ln p) = {math.sqrt(lp):.3f}, rms/sqrt(ln p) = {rms/math.sqrt(lp):.3f}')
tek = sum(1 for i in range(1, n) if (V[i] > 0) != (V[i - 1] > 0)); print(f'tekenwisselingen van V: {tek}; laatste tekenwisseling bij n = {max(i for i in range(1, n) if (V[i] > 0) != (V[i - 1] > 0))} (W is oneven, dus nooit 0)')
BLAUW = C.KLEUR[13]; ROOD = C.KLEUR[3]; GRIJS = (150, 150, 150)
img = C.Img(900, 900)
A = Paneel(img, 0, 0, 900, 900, 0, n, -8.5 * math.sqrt(P[-1]), 8.5 * math.sqrt(P[-1]))
A.xas(100000); A.yas(5000)
xs = list(range(0, n, 50)); A.kromme(xs, [8 * math.sqrt(P[i]) for i in xs], ROOD, 2); A.kromme(xs, [-8 * math.sqrt(P[i]) for i in xs], ROOD, 2)
A.kromme(xs, [math.sqrt(2 * P[i] * math.log(P[i])) for i in xs], GRIJS, 1); A.kromme(xs, [-math.sqrt(2 * P[i] * math.log(P[i])) for i in xs], GRIJS, 1)
A.lijn(0, 0, n, 0, C.ZWART, 1)
stap = max(1, n // 900 // 4)
A.kromme(list(range(0, n, stap)), [V[i] for i in range(0, n, stap)], BLAUW, 1)
A.kader(0, 200, -140, 140); A.rand(); img.save(C.OUT + '3204_alternerendesom_uit.png')
img = C.Img(900, 900)
B = Paneel(img, 0, 0, 900, 900, 0, 200, -140, 140); B.xas(20); B.yas(20)
xs = list(range(1, 200)); B.kromme(xs, [8 * math.sqrt(P[i]) for i in xs], ROOD, 2); B.kromme(xs, [-8 * math.sqrt(P[i]) for i in xs], ROOD, 2)
B.lijn(0, 0, 200, 0, C.ZWART, 1)
B.kromme(xs, [V[i] for i in xs], (190, 200, 230), 1)
for i in range(200):
    if i: B.lijn(i - 1, W[i - 1], i, W[i], GRIJS, 1)
for i in range(200): B.stip(i, W[i], 3.5, BLAUW if W[i] > 0 else ROOD)
B.rand(); img.save(C.OUT + '3204_alternerendesom_in.png')
print('tijd', round(time.time() - t0, 1), 's')

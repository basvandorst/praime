"""32-19 Commas-rij A121805 (Angelini): a(1)=1, a(n+1) = kleinste getal > a(n) met a(n+1)−a(n) = 10·L + F,
L = laatste cijfer van a(n), F = eerste cijfer van a(n+1). Elke stap zet L ↦ L+F (mod 10): binnen een blok met
vaste F loopt L over één baan, dus een blok gebruikt maar één baan van verschillen. 10×10-raster (L, F) van de
frequentie van verschil D = 10L+F; zeven cellen blijven leeg: D = 4, 24, 44, 64, 84 (F=4) en 15, 65 (F=5).
Verklaring: writeup/980.md (baan + pariteitsinvariant a(n+1) ≡ a(n)+F mod 2)."""
import sys, time
sys.path.insert(0, 'code'); import r32_common as C
t0 = time.time()

def genereer(Nterms):
    a = 1; cnt = [[0] * 10 for _ in range(10)]; stappen = 0
    while stappen < Nterms:
        L = a % 10; nxt = None
        for f in range(1, 10):
            cand = a + 10 * L + f
            if int(str(cand)[0]) == f: nxt = cand; F = f; break
        if nxt is None: break
        cnt[L][F] += 1; a = nxt; stappen += 1
    return cnt, a, stappen

cnt, laatste, m = genereer(100_000)
print(f'A121805: {m} stappen gegenereerd, tot a = {laatste}')
leeg = [10 * L + F for L in range(10) for F in range(10) if cnt[L][F] == 0 and not (F == 0)]
# F=0 kan nooit (eerste cijfer ≥ 1); de echte "verboden" verschillen zijn met F ≥ 1:
verboden = sorted(10 * L + F for L in range(10) for F in range(1, 10) if cnt[L][F] == 0)
print('verboden verschillen (F≥1, nul waarnemingen):', verboden)
print('  verwacht (writeup 980): 4, 15, 24, 44, 64, 65, 84')
alle = sorted(((cnt[L][F], 10 * L + F) for L in range(10) for F in range(1, 10) if cnt[L][F]), reverse=True)
print('top-6 verschillen (count, D):', alle[:6])
print('zeldzaamste 4:', alle[-4:])
# controlemeting: pariteitsinvariant a(n+1) ≡ a(n) + F (mod 2) — hertel direct
a = 1; ok = True
for _ in range(20000):
    L = a % 10
    for f in range(1, 10):
        cand = a + 10 * L + f
        if int(str(cand)[0]) == f:
            if (cand - a - f) % 2 != 0: ok = False
            a = cand; break
print('pariteitsinvariant (a(n+1)−a(n)−F even, want = 10L) over 20000 stappen:', ok)

# ---------- beeld ----------
import math
mx = max(max(r) for r in cnt)
def kl(v):
    if v == 0: return (18, 18, 18)
    f = math.log(v + 1) / math.log(mx + 1)
    return (int(235 - f * 205), int(238 - f * 150), int(250 - f * 40))
from r31_paneel import Paneel
# uit: 10×10 kleurraster (rij L boven→onder = 0→9, kolom F = 0→9)
img = C.Img(900, 900)
P = Paneel(img, 60, 30, 876, 846, 0, 10, 0, 10); P.rand()
for L in range(10):
    for F in range(10):
        P.vak(F, 9 - L, 1, 1, kl(cnt[L][F]))
        if cnt[L][F] == 0 and F >= 1:            # verboden cel: rood kruis
            cx, cy = P.px(F + 0.5, 9 - L + 0.5)
            for d in range(-14, 15): P.put(int(cx) + d, int(cy) + d, (220, 50, 50)); P.put(int(cx) + d, int(cy) - d, (220, 50, 50))
P.kader(4, 6, 0, 10)                              # kolommen F=4,5 (alle verboden cellen)
for F in range(10): img.text(int(P.px(F + 0.4, 0)[0]), 854, str(F), C.ZWART, 2)
for L in range(10): img.text(40, int(P.px(0, 9 - L + 0.5)[1]) - 5, str(L), C.ZWART, 2)
img.save(C.OUT + '3219_commas_uit.png')

# in: zelfde raster met het aantal per cel
img = C.Img(900, 900)
P = Paneel(img, 60, 30, 876, 846, 0, 10, 0, 10); P.rand()
for L in range(10):
    for F in range(10):
        v = cnt[L][F]; P.vak(F, 9 - L, 1, 1, kl(v))
        if F == 0: continue
        col = (235, 60, 60) if v == 0 else (C.WIT if v > mx * 0.35 else C.ZWART)
        P.tekst(F + 0.08, 9 - L + 0.62, str(v), col, 2)
for F in range(10): img.text(int(P.px(F + 0.4, 0)[0]), 854, str(F), C.ZWART, 2)
for L in range(10): img.text(40, int(P.px(0, 9 - L + 0.5)[1]) - 5, str(L), C.ZWART, 2)
img.save(C.OUT + '3219_commas_in.png')
print('tijd', round(time.time() - t0, 1), 's')

"""32-49 Legendre-tapijt van buurpriemen (eigen idee). Raster k = 1..64 (y) x n = 1..800 (x); cel = Legendre-symbool
(p_n / p_{n+k}), +1 of -1. Kleur: +1 donker, -1 licht. Door kwadratische reciprociteit is (p_n/q)(q/p_n) = (-1)^{...},
met p_n, q beide oneven; het teken hangt af van p_n, q mod 4, wat een dambordstructuur mod 4 in de rijen legt. We meten per k
het aandeel +1 (dicht bij 1/2) en de lag-1-autocorrelatie langs n (maat voor 'runs'). Uitgezoomd het hele tapijt; ingezoomd
k = 1..16, n = 1..160. Theorie: Gauss' kwadratische reciprociteit; de buurpriem-toepassing is eigen."""
import sys, time
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
NN = 800; KK = 64
P = [p for p in C.priemen(8200) if p > 2][:NN + KK + 2]   # oneven priemen p_1 = 3, ... (reciprociteit exact)
def leg(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1
# cel[k][n] = (p_n / p_{n+k}); p_1 = P[0]
cel = [[0] * (NN + 1) for _ in range(KK + 1)]
for k in range(1, KK + 1):
    for n in range(1, NN + 1):
        cel[k][n] = leg(P[n - 1], P[n - 1 + k])
plus = sum(1 for k in range(1, KK + 1) for n in range(1, NN + 1) if cel[k][n] == 1)
tot = KK * NN
print(f"cellen: {tot}; aandeel +1: {100*plus/tot:.2f} %  (verwacht ~50 %)")
print("k: aandeel +1 | lag-1 autocorrelatie langs n")
for k in (1, 2, 4, 8, 16, 32, 64):
    rij = [cel[k][n] for n in range(1, NN + 1)]
    pl = 100 * sum(1 for x in rij if x == 1) / NN
    m = sum(rij) / NN
    num = sum((rij[i] - m) * (rij[i + 1] - m) for i in range(NN - 1))
    den = sum((x - m) ** 2 for x in rij)
    ac = num / den if den else 0.0
    print(f"  k={k:2d}: {pl:5.1f} %   ac1 = {ac:+.3f}")
# reciprociteit-controle: (p_n/q)*(q/p_n) == (-1)^((p_n-1)/2 * (q-1)/2)
bad = 0
for n in range(1, 50):
    for k in range(1, 20):
        a = P[n - 1]; q = P[n - 1 + k]
        lhs = leg(a, q) * leg(q, a); rhs = (-1) ** (((a - 1) // 2) * ((q - 1) // 2))
        if lhs != rhs: bad += 1
print(f"reciprociteit (p/q)(q/p) = (-1)^((p-1)/2 (q-1)/2): afwijkingen {bad} (verwacht 0)")

POS = (36, 44, 92); NEG = (232, 196, 92)
def teken(v, r):
    for k in range(1, KK + 1):
        if not (v.y0 - 1 <= k <= v.y1 + 1): continue
        for n in range(1, NN + 1):
            if not (v.x0 - 1 <= n <= v.x1 + 1): continue
            v.vak(n - 0.5, k - 0.5, 1, 1, POS if cel[k][n] == 1 else NEG)
C.tweeluik("3249_legendretapijt", teken, (0.5, NN + 0.5, 0.5, KK + 0.5), (0.5, 160.5, 0.5, 16.5), r_uit=1, r_in=1)
print("klaar", round(time.time() - T0, 1), "s")

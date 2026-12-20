"""Ronde 31.46: Gauss-cirkelprobleem op het (a,b)-veld: aantal lijststippen in de schijf met straal R rond (a₀,b₀)
tegen de voorspelling Σ over roosterpunten van de lokale dichtheid 2·C(2b)/(ln(a−b)·ln(a+b)) (Hardy–Littlewood-paarfactor),
en de naïeve πR²·ρ. Gauss 1801 / Sierpiński 1906: roosterfout O(R^{2/3}); Poissonpunten: fout ∝ R."""
import sys, math, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
PUNT = {(r[0], r[1]) for r in C.S}
C2 = 0.6601618158                                           # tweelingpriemconstante
def hl(b):                                                  # Hardy–Littlewood-factor voor priemparen op afstand 2b
    f = 2 * C2; n = b
    while n % 2 == 0: n //= 2
    while n > 1:
        p = C.spf[n]; f *= (p - 1) / (p - 2)
        while n % p == 0: n //= p
    return f
def dicht(a, b, naief=False):
    p, q = a - b, a + b
    if b < 1 or (a + b) % 2 == 0 or p < 3 or q > C.mN or p * q > C.mN: return 0.0
    return (4.0 if naief else 2 * hl(b)) / (math.log(p) * math.log(q))      # per toegestane cel (a+b oneven): 4C₂Π/(ln p ln q)
# kalibratie op het hele veld: 2/ln n overschat de priemdichtheid hier (li − π > 0), dus één constante c = N / Σ voorspeld
cellen = [((p + q) // 2, (q - p) // 2) for p in range(3, 126, 2) for q in range(p + 2, C.mN // p + 1, 2)]   # alle toegestane cellen van het veld
tot_hl = sum(dicht(a, b) for a, b in cellen); tot_na = sum(dicht(a, b, True) for a, b in cellen)
c_hl, c_na = len(C.S) / tot_hl, len(C.S) / tot_na
print(f'kalibratie: N = {len(C.S)}, Σ HL-dichtheid = {tot_hl:.1f} (c = {c_hl:.3f}), Σ naïef = {tot_na:.1f} (c = {c_na:.3f})')
def tel(a0, b0, R):
    n = 0; e = 0.0; en = 0.0
    for a in range(a0 - int(R), a0 + int(R) + 1):
        for b in range(b0 - int(R), b0 + int(R) + 1):
            if (a - a0) ** 2 + (b - b0) ** 2 <= R * R:
                if (a, b) in PUNT: n += 1
                e += dicht(a, b); en += dicht(a, b, True)
    return n, c_hl * e, c_na * en
A0, B0 = 70, 25
rijen = []
for R in range(3, 31):
    n, e, en = tel(A0, B0, R); rijen.append((R, n, e, en))
print('R  N(R)  voorspeld(HL,gekalibreerd)  naief(gekal.)  fout  fout/sqrt(voorsp)')
for R, n, e, en in rijen:
    if R % 3 == 0: print(f'{R:2d} {n:4d} {e:8.1f} {en:8.1f} {n - e:7.1f} {(n - e) / math.sqrt(e):6.2f}')
# meting (Gauss-cirkel): spreiding van de telfout N − c_R·E over 40 schijven per straal R, lokaal gekalibreerd (c_R = ΣN/ΣE),
# als functie van R: Poisson ∝ R (θ = 1), rooster/hyperuniform ∝ R^{θ} met θ ≤ 2/3 (Sierpiński 1906), vermoeden ½+ε (Hardy 1915)
# niet-overlappende schijven, betegeld in de driehoek b ≥ R+1, a−b ≥ R+3, a+R ≤ 125 (het veld buiten a > 125 is alleen de dunne p=3,5,7-rijen)
print('R  aantal  c_R  sd(fout)  sd/sqrt(E)  (Poisson 1)')
Rs, sds, ratios = [], [], []
for R in (3, 4, 5, 6, 8, 10, 12, 14):
    mid = [(a0, b0) for b0 in range(R + 1, 125, 2 * R + 1) for a0 in range(b0 + R + 3, 126 - R, 2 * R + 1)]
    tt = [tel(a0, b0, R) for a0, b0 in mid]
    cR = sum(t[0] for t in tt) / sum(t[1] for t in tt)
    f = [t[0] - cR * t[1] for t in tt]; sd = math.sqrt(sum(x * x for x in f) / (len(f) - 1)); Em = cR * sum(t[1] for t in tt) / len(tt)
    Rs.append(R); sds.append(sd); ratios.append(sd / math.sqrt(Em))
    print(f'{R:2d} {len(mid):4d} {cR:6.3f} {sd:7.2f} {sd / math.sqrt(Em):6.3f}')
xs = [math.log(R) for R in Rs]; ys = [math.log(v) for v in sds]; mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
theta = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
print(f'sd(fout) ~ R^θ: θ = {theta:.2f}  (Poisson 1, Sierpiński-rooster ≤ 2/3); gemiddelde sd/√E = {sum(ratios) / len(ratios):.3f}, var-verhouding ≈ {(sum(ratios) / len(ratios)) ** 2:.2f}')
R, n, e, en = rijen[-1]
print(f'centrale schijf R=30: N={n}, HL-voorspelling {e:.1f} (verhouding {n / e:.3f}), naief {en:.1f} (verhouding {n / en:.3f})')
RO = (214, 39, 40); BL = (31, 119, 180); GR = (175, 175, 175)
def cirkel(v, cx, cy, R, c):
    n = int(2 * math.pi * R * v.sx) + 24
    for i in range(n):
        t0 = 2 * math.pi * i / n; t1 = 2 * math.pi * (i + 1) / n
        v.lijn(cx + R * math.cos(t0), cy + R * math.sin(t0), cx + R * math.cos(t1), cy + R * math.sin(t1), c)
def teken(v, r):
    fijn = v.x1 - v.x0 < 60
    # toegestane roostercellen licht (a+b oneven, 3 ≤ a−b, m ≤ m_N) in de zoom
    if fijn:
        for a in range(int(v.x0), int(v.x1) + 1):
            for b in range(int(v.y0), int(v.y1) + 1):
                if dicht(a, b) > 0: v.stip(a, b, 1.2, (225, 225, 220))
    for a, b, m, p, q in C.S:
        d = math.hypot(a - A0, b - B0)
        v.stip(a, b, r, RO if d <= 30 else C.kleur(p) if not fijn else GR)
    for R in (10, 20, 30): cirkel(v, A0, B0, R, C.ZWART)
    if fijn:
        for R in (3, 5, 7, 15, 25): cirkel(v, A0, B0, R, GR)
    v.stip(A0, B0, r + 1, C.ZWART)
C.tweeluik('3146_gausscirkel', teken, (0, 130, -2, 128), (A0 - 16, A0 + 16, B0 - 16, B0 + 16), W=900, H=900, r_uit=1.6, r_in=5)
print('klaar', round(time.time() - T0, 2), 's')

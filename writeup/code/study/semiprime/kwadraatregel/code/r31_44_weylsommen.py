"""Ronde 31.44: Weyl-sommen S_n(α) = Σ_{k≤n} e^{2πi p_k α} als pad in het complexe vlak voor α = 1/3, 1/5, √2
(Weyl 1916: equidistributie ⇔ S_n = o(n)); zelfde voor de lijst. Drie panelen naast elkaar, priemen rood, lijst blauw."""
import sys, math, cmath, time
sys.path.insert(0, 'code')
import r31_common as C
T0 = time.time()
ALF = [(1 / 3, '1/3'), (1 / 5, '1/5'), (math.sqrt(2), 'sqrt2')]
def pad(lst, a):
    z = 0j; out = [z]
    for n in lst: z += cmath.exp(2j * math.pi * n * a); out.append(z)
    return out
Ms = [r[2] for r in C.S]
paden = {(nm, 'p'): pad(C.PR, a) for a, nm in ALF}; paden.update({(nm, 's'): pad(Ms, a) for a, nm in ALF})
for a, nm in ALF:
    for wie, lst in (('priemen', C.PR), ('lijst', Ms)):
        z = paden[(nm, 'p' if wie == 'priemen' else 's')][-1]; n = len(lst)
        print(f'α={nm:6s} {wie:8s} |S_n|/n = {abs(z)/n:.4f}  |S_n|/√n = {abs(z)/math.sqrt(n):.3f}  eindpunt = ({z.real:.1f}, {z.imag:.1f})')
# voorspelling α=1/3: priemen residuen 1,2 → drift −½ per stap; lijst: m≡0 (3q) telt +1
f0 = sum(1 for m in Ms if m % 3 == 0) / len(Ms)
print('voorspelde drift/stap α=1/3: priemen −0,5; lijst', round(f0 - (1 - f0) / 2, 4), ' (aandeel 3q =', round(f0, 4), ')')
RO = (214, 39, 40); BL = (31, 119, 180)
def teken_pad(v, P, c, r, dx, dy, sc):
    for i in range(len(P) - 1):
        a, b = P[i], P[i + 1]
        v.lijn(dx + a.real * sc, dy + a.imag * sc, dx + b.real * sc, dy + b.imag * sc, c)
    v.stip(dx + P[-1].real * sc, dy + P[-1].imag * sc, r, c)
def teken(v, r):
    # wereld: x in [0,3] drie panelen, y in [0,1]; per paneel een eigen schaal
    for k, (a, nm) in enumerate(ALF):
        cx, cy = k + 0.5, 0.5
        v.lijn(k, 0, k, 1, C.RASTER); v.lijn(k, cy, k + 1, cy, C.RASTER); v.lijn(cx, 0, cx, 1, C.RASTER)
        Pp, Ps = paden[(nm, 'p')], paden[(nm, 's')]
        if nm == 'sqrt2': sc = 0.45 / max(max(abs(z) for z in Pp), max(abs(z) for z in Ps))
        else: sc = 0.9 / (abs(Ps[-1].real) + abs(Pp[-1].real) + 1)      # drift langs negatieve reële as
        ox = cx if nm == 'sqrt2' else k + 0.95
        if v.x1 - v.x0 < 2:                                              # ingezoomd: eerste 120 stappen van α = 1/3, vaste schaal
            if nm != '1/3': continue
            Pp, Ps = Pp[:161], Ps[:161]; sc = 0.9 / 100; ox = k + 0.98 - sc * max(max(z.real for z in Pp), max(z.real for z in Ps))
            teken_pad(v, Ps, BL, r, ox, cy + 0.14, sc); teken_pad(v, Pp, RO, r, ox, cy - 0.14, sc); continue
        teken_pad(v, Ps, BL, r, ox, cy, sc); teken_pad(v, Pp, RO, r, ox, cy, sc)
        if v.x1 - v.x0 >= 2:
            v.tekst(k + 0.02, 0.98, [3, 5, 2][k], C.ZWART, 2)
    v.lijn(3, 0, 3, 1, C.RASTER)
C.tweeluik('3144_weylsommen', teken, (0, 3, 0, 1), (0.0, 1.0, 0.0, 1.0), W=900, H=300, r_uit=2, r_in=3)
# het ingezoomde beeld krijgt een eigen hoogte: overschrijf met vierkant venster
v2 = C.View(0.0, 1.0, 0.25, 0.75, W=900, H=450); teken(v2, 4); v2.save(C.OUT + '3144_weylsommen_in.png')
print('klaar', round(time.time() - T0, 2), 's')

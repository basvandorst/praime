"""Ronde 20, idee 7: kostenladder voor RSA-formaat (p ≈ q) op deze machine, 20–130 cijfers: gemeten, voorspeld, literatuur; implementatiekloof in factor en cijfers."""
import math, re, time
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
def L(d, c):  # L_N[1/2, c] voor N ≈ 10^d
    ln = d * math.log(10); return math.exp(c * math.sqrt(ln * math.log(ln)))
# gemeten SIQS (results/siqs_schaal.txt, zeef+LA, 2 kernen)
siqs = {30: 0.11, 36: 0.04, 42: 0.09, 48: 0.42, 54: 1.35, 60: 4.85, 66: 16.74, 72: 73.7, 78: 337.7, 84: 1443.5}
# RSA-100: voorspelling uit r20_06 (zeef 11,6–12,7 u + Gauss 12–27 min)
rsa100 = (11.6*3600 + 12*60, 12.7*3600 + 27*60)
# rho: 1,8·√p iteraties à 10,5 ns (C, r19_05), p ≈ 10^(d/2)
def rho_s(d): return 1.8 * 10 ** (d / 4) * 10.5e-9
def hyper_s(d, rmin1=0.05):  # hyperbool bij q/p − 1 = 0,05 (RSA-100-achtig): d ≈ b²/(2√m) met b ≈ rmin1·√m/2 → stappen ≈ rmin1²·√m/8, 0,9 ns
    m = 10 ** d; return (rmin1 ** 2) * math.sqrt(m) / 8 * 0.9e-9
# fit van SIQS 60–84 + RSA-100-voorspelling: t = C · L[1/2, c]
pts = [(d, t) for d, t in siqs.items() if d >= 60] + [(100, math.sqrt(rsa100[0]*rsa100[1]))]
xs = [math.sqrt(d*math.log(10)*math.log(d*math.log(10))) for d, _ in pts]; ys = [math.log(t) for _, t in pts]
n = len(pts); mx = sum(xs)/n; my = sum(ys)/n
c = sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs); lnC = my - c*mx
P(f"Fit SIQS 60–100 cijfers: t = {math.exp(lnC):.2e} s · L_N[1/2, {c:.3f}]  (theorie c = 1)")
def siqs_fit(d): return math.exp(lnC) * L(d, c)
def fmt(s):
    if s < 1e-3: return f"{s*1e6:.0f} µs"
    if s < 1: return f"{s*1e3:.1f} ms"
    if s < 120: return f"{s:.2f} s"
    if s < 7200: return f"{s/60:.0f} min"
    if s < 3*86400: return f"{s/3600:.1f} u"
    if s < 400*86400: return f"{s/86400:.0f} d"
    y = s/86400/365.25
    return f"{y:.1f} jaar" if y < 1e4 else f"10^{math.log10(y):.1f} jaar"
P("\nKostenladder RSA-formaat (q/p ≈ 1,0–1,1), deze machine (2 kernen, 3 GB):")
P(" cijfers N | rho (1,8√p, C)   | hyperbool (q/p=1,05) | SIQS gemeten | SIQS fit     | beste       | bron")
for d in (20, 24, 28, 30, 36, 42, 48, 54, 60, 66, 72, 78, 84, 90, 100, 110, 120, 129, 155):
    r = rho_s(d); h = hyper_s(d); sm = siqs.get(d); sf = siqs_fit(d)
    best = min([(r, 'rho'), (h, 'hyperbool')] + ([(sm, 'SIQS')] if sm else [(sf, 'SIQS (fit)')] if d >= 30 else []))
    if d == 100: sm_s = f"{fmt(rsa100[0])}–{fmt(rsa100[1])} (voorspeld)"
    else: sm_s = fmt(sm) if sm else "—"
    bron = "gemeten" if sm else ("lopende run" if d == 100 else "extrapolatie")
    P(f"  {d:4d}     | {fmt(r):16s} | {fmt(h):20s} | {sm_s:12s} | {fmt(sf):12s} | {best[1]:11s} | {bron}")
P("  (rho boven 24 cijfers en SIQS-fit boven 100 cijfers zijn extrapolaties; de 155-regel is alleen om te laten zien dat daar NFS nodig is)")
# literatuur-kloof
lit = [("CADO-NFS, thuis-pc (GitHub-lab, NV)", 286), ("YAFU SIQS, één EPYC 9655 (arXiv 2026)", 157.7), ("YAFU getuned, één EPYC 9655", 122.1),
       ("CADO-NFS, 2-core MacBook-VM 2017 (NV)", 2350), ("msieve QS, Athlon 64 (2009)", 4*3600), ("MasPar 1991 (≈ 3 CPU-dagen)", 3*86400)]
ours = math.sqrt(rsa100[0]*rsa100[1])
P(f"\nImplementatiekloof op RSA-100 (onze voorspelling {fmt(ours)} = {ours:.0f} s):")
for naam, t in lit:
    f = ours / t
    # kloof in cijfers: hoeveel cijfers kleiner moet N zijn opdat onze SIQS even snel is: siqs_fit(d') = t
    lo, hi = 20.0, 130.0
    for _ in range(60):
        mid = (lo+hi)/2
        if siqs_fit(mid) < t: lo = mid
        else: hi = mid
    P(f"  {naam:42s} {fmt(t):>10s}: factor {f:8.1f} = {math.log10(f):.1f} decaden = {100-lo:+.1f} cijfers achterstand" if f >= 1 else f"  {naam:42s} {fmt(t):>10s}: wij zijn {1/f:.0f}× sneller (de machine van 1991)")
P("  Per-kern-vergelijking: 2-core VM 2350 s tegen onze 2 kernen ≈ 45 000 s → factor ≈ 19 is de zuiverste maat voor de implementatiekloof (DLP, bucket sieving, blok-Lanczos, C-resieving ontbreken).")
# GNFS-kruising: literatuur 90–110 cijfers; theoretische verhouding
def LN(d, a, cc):
    ln = d*math.log(10); return math.exp(cc * ln**a * math.log(ln)**(1-a))
P("\nGNFS-kruising (bekende theorie): QS L[1/2, 1], GNFS L[1/3, 1,923]; met o(1)=0 kruisen ze bij ≈ 124 cijfers, in de praktijk (msieve/CADO) bij 90–110 cijfers.")
for d in (80, 90, 100, 110, 120, 130):
    P(f"  {d} cijfers: L[1/2,1] / L[1/3,1,923] = 10^{math.log10(LN(d,0.5,1.0)/LN(d,1/3,1.923)):+.2f}  (ratio zonder constanten)")
P("  Op deze machine zou een GNFS met dezelfde implementatiekloof RSA-100 in ≈ 19 × 286 s ≈ 1,5 u doen tegen 12 u SIQS: GNFS zou hier al vanaf ≈ 90 cijfers winnen — maar wij hebben geen GNFS; eerlijk: dit is een schatting uit twee literatuurgetallen.")
P(f"\nrekentijd {time.time()-t0:.2f} s")
open('results/r20_07.txt', 'w').write('\n'.join(out) + '\n')

"""Ronde 28, idee 10: Riemann-nulpunten in S(x). Analyse van results/r28_10_raw.txt (code/r28_10_riemann.c): exacte S(x) in 1600 logaritmische punten
10⁶ … 4·10⁹ en het residu D(x) = Σ_{3≤p≤√x} [π(x/p) − R(x/p)] (R = Riemann-functie, zodat de gladde delen incl. −½li(√y) weg zijn).
Expliciete formule: π(y) − R(y) ≈ −Σ_ρ R(y^ρ) ≈ −2 Σ_{γ>0} Re[y^ρ/(ρ ln y)], dus D(x) ≈ −2 Re Σ_γ (x^ρ/ρ)·A_γ(x) met A_γ(x) = Σ_{p≤√x} p^{−ρ}/ln(x/p).
Schaal: |A_γ| ~ Σ p^{−½}/ln x ~ 2x^{¼}/ln²x ⇒ D ~ x^{¾}/ln²x. Toets: (1) voorspelling met de eerste 30 nulpunten tegen D(x): correlatie, amplitude;
(2) Fourier in ln x van D·ln²x/x^{¾}: pieken bij γ₁ = 14,13, γ₂ = 21,02, …"""
import math, os, time, cmath
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
ZEROS = [14.134725142, 21.022039639, 25.010857580, 30.424876126, 32.935061588, 37.586178159, 40.918719012, 43.327073281, 48.005150881, 49.773832478,
         52.970321478, 56.446247697, 59.347044003, 60.831778525, 65.112544048, 67.079810529, 69.546401711, 72.067157674, 75.704690699, 77.144840069,
         79.337375020, 82.910380854, 84.735492981, 87.425274613, 88.809111208, 92.491899271, 94.651344041, 95.870634228, 98.831194218, 101.317851006]
xs = []; S = []; D = []; Sli = []; SR = []
for line in open('results/r28_10_raw.txt'):
    if line.startswith('#'): continue
    f = line.split(); xs.append(float(f[0])); S.append(float(f[1])); D.append(float(f[2])); Sli.append(float(f[3])); SR.append(float(f[4]))
n = len(xs)
P(f"# Ronde 28 idee 10: Riemann-nulpunten in S(x) — {n} punten x = {xs[0]:.0e} … {xs[-1]:.1e}; D(x) = S − Σ[R(x/p) − π(p)] = Σ_p [π(x/p) − R(x/p)]")
# schaal
def norm(x): return x**0.75 / math.log(x)**2
Dn = [d / norm(x) for d, x in zip(D, xs)]
mean = sum(Dn)/n; rms = math.sqrt(sum((d-mean)**2 for d in Dn)/n)
P(f"\n[1] schaal: D(x)·ln²x/x^¾ heeft gemiddelde {mean:+.4f} en rms {rms:.4f} over alle punten; per decade: " +
  ', '.join(f"10^{e}–10^{e+1}: rms {math.sqrt(sum(d*d for d, x in zip(Dn, xs) if 10**e <= x < 10**(e+1))/max(1,sum(1 for x in xs if 10**e <= x < 10**(e+1)))):.3f}" for e in range(6, 10)))
P(f"    ter vergelijking: (S − S_li)·ln²x/x^¾ (li-model, zonder R-correctie) gemiddelde {sum((s-l)/norm(x) for s,l,x in zip(S,Sli,xs))/n:+.3f}: de −½li(√y)-bias domineert daar; (S − S_R) = D per definitie.")
# voorspelling met nulpunten: D_pred(x) = −2 Re Σ_γ x^ρ/ρ · A_γ(x)
# priemen tot √(4e9) ≈ 63246
LIM = int(math.sqrt(xs[-1])) + 2; sv = bytearray([1])*(LIM+1); sv[0]=sv[1]=0
for i in range(2, int(LIM**0.5)+1):
    if sv[i]: sv[i*i::i] = bytearray(len(range(i*i, LIM+1, i)))
PR = [p for p in range(3, LIM+1) if sv[p]]
lnp = [math.log(p) for p in PR]; isq = [1/math.sqrt(p) for p in PR]
NZ_sets = (1, 3, 10, 30)
pred = {k: [0.0]*n for k in NZ_sets}
# A_γ(x) incrementeel: voor elke x de som over p ≤ √x; sorteer x oplopend (al zo); houd per γ de partiële som van p^{-ρ} bij (zonder 1/ln(x/p), die hangt van x af).
# benadering: 1/ln(x/p) varieert per p; doe exact maar beperk kosten: 1600 x × ~6300 p × 30 γ = 3·10⁸ complexe ops: te veel in Python.
# Truc: schrijf 1/ln(x/p) = 1/(L − ln p) en ontwikkel niet; in plaats daarvan bereken A_γ exact voor 160 van de 1600 punten (elke 10e) en interpoleer lineair in ln x.
sub = list(range(0, n, 10)) + [n-1]
A = {g: {} for g in ZEROS}
for j in sub:
    x = xs[j]; L = math.log(x); sq = math.sqrt(x)
    ps = [(lp, w) for p, lp, w in zip(PR, lnp, isq) if p <= sq]
    for g in ZEROS:
        acc = 0j
        for lp, w in ps:
            acc += w * cmath.exp(-1j * g * lp) / (L - lp)
        A[g][j] = acc
P(f"    A_γ(x) berekend in {len(sub)} steunpunten ({time.time()-t0:.1f} s); |A_γ₁|·ln²x/x^¼ bij x = 10⁶, 10⁸, 4·10⁹: " +
  ', '.join(f"{abs(A[ZEROS[0]][j])*math.log(xs[j])**2/xs[j]**0.25:.3f}" for j in (sub[0], sub[len(sub)//2], sub[-1])))
def A_interp(g, j):
    # lineaire interpolatie van Re/Im tussen steunpunten
    lo = (j // 10) * 10; hi = min(lo + 10, n - 1)
    if hi == lo or j == lo: return A[g][lo]
    t = (j - lo) / (hi - lo); return A[g][lo] * (1 - t) + A[g][hi] * t
for j in range(n):
    x = xs[j]; L = math.log(x)
    tot = 0.0
    for k, g in enumerate(ZEROS):
        rho = 0.5 + 1j * g
        term = -2 * (cmath.exp(rho * L) / rho * A_interp(g, j)).real
        tot += term
        if k + 1 in NZ_sets: pred[k + 1][j] = tot
def corr(u, v):
    mu = sum(u)/len(u); mv = sum(v)/len(v); su = math.sqrt(sum((a-mu)**2 for a in u)); sv_ = math.sqrt(sum((b-mv)**2 for b in v))
    return sum((a-mu)*(b-mv) for a, b in zip(u, v)) / (su * sv_)
P(f"\n[2] voorspelling uit de expliciete formule met de eerste k nulpunten tegen D(x) (alle {n} punten):")
for k in NZ_sets:
    pn = [p / norm(x) for p, x in zip(pred[k], xs)]
    res = [d - p for d, p in zip(Dn, pn)]; rr = math.sqrt(sum(r*r for r in res)/n)
    slope = sum(d*p for d, p in zip(Dn, pn)) / sum(p*p for p in pn)
    P(f"    k = {k:>2}: corr(D, voorspelling) = {corr(Dn, pn):+.4f}, regressiehelling D ≈ {slope:.3f}·voorspelling, rms(D) {rms:.4f} → rms(rest) {rr:.4f} ({1 - rr**2/rms**2:.1%} van de variantie verklaard)")
# per decade correlatie voor k = 30
pn30 = [p / norm(x) for p, x in zip(pred[30], xs)]
P("    per decade (k = 30): " + ', '.join(f"10^{e}–10^{e+1}: corr {corr([d for d,x in zip(Dn,xs) if 10**e<=x<10**(e+1)],[p for p,x in zip(pn30,xs) if 10**e<=x<10**(e+1)]):+.3f}" for e in range(6, 10)))
# Fourier in ln x
u = [math.log(x) for x in xs]; U = u[-1] - u[0]; du = U / (n - 1)
def spectrum(sig, tmin=2.0, tmax=110.0, dt=0.05):
    m = sum(sig)/n; w = [(s - m) * (0.5 - 0.5*math.cos(2*math.pi*i/(n-1))) for i, s in enumerate(sig)]   # Hann
    res = []
    t = tmin
    while t <= tmax:
        z = sum(ww * cmath.exp(-1j * t * uu) for ww, uu in zip(w, u))
        res.append((t, abs(z) * 2 / n)); t += dt
    return res
sp = spectrum(Dn)
P(f"\n[3] Fourier (Hann) van D·ln²x/x^¾ in ln x over [{u[0]:.2f}, {u[-1]:.2f}] (lengte {U:.2f}, resolutie ≈ {2*math.pi/U:.2f}):")
# lokale maxima
peaks = [(t, a) for i, (t, a) in enumerate(sp) if 0 < i < len(sp)-1 and a > sp[i-1][1] and a > sp[i+1][1]]
peaks.sort(key=lambda p: -p[1])
P("    tien hoogste pieken (t, amplitude): " + ', '.join(f"({t:.2f}, {a:.3f})" for t, a in peaks[:10]))
P("    amplitude bij de nulpunten γ₁..γ₁₀: " + ', '.join(f"γ={g:.2f}: {max(a for t, a in sp if abs(t-g) <= 0.4):.3f}" for g in ZEROS[:10]))
noise = sorted(a for t, a in sp if all(abs(t-g) > 1.5 for g in ZEROS)); med = noise[len(noise)//2]
P(f"    ruisniveau (mediaan van het spectrum buiten ±1,5 van alle nulpunten): {med:.3f}; piek bij γ₁ is {max(a for t,a in sp if abs(t-ZEROS[0])<=0.4)/med:.1f}× ruis, bij γ₂ {max(a for t,a in sp if abs(t-ZEROS[1])<=0.4)/med:.1f}×")
# spectrum van de voorspelling ter vergelijking
spp = spectrum(pn30); pk2 = sorted([(t, a) for i, (t, a) in enumerate(spp) if 0 < i < len(spp)-1 and a > spp[i-1][1] and a > spp[i+1][1]], key=lambda p: -p[1])
P("    zelfde spectrum van de 30-nulpunten-voorspelling, vijf hoogste pieken: " + ', '.join(f"({t:.2f}, {a:.3f})" for t, a in pk2[:5]))
# controle: Fourier van de niet-genormeerde rest na aftrek van de voorspelling
resid = [d - p for d, p in zip(Dn, pn30)]; spr = spectrum(resid)
P("    spectrum van D − voorspelling(30): amplitude bij γ₁, γ₂, γ₃: " + ', '.join(f"{max(a for t,a in spr if abs(t-g)<=0.4):.3f}" for g in ZEROS[:3]) + f"; mediaan {sorted(a for t,a in spr)[len(spr)//2]:.3f}")
# ruwe tabel in bestand
P("\n[4] steekproef (x, S, D, voorspelling k=30, D·ln²x/x^¾):")
for j in range(0, n, n//12):
    P(f"    x = {xs[j]:.3e}: S = {S[j]:.0f}, D = {D[j]:+.1f}, voorspeld {pred[30][j]:+.1f}, genormeerd {Dn[j]:+.3f}")
P("\nBekende theorie: expliciete formule van Riemann–von Mangoldt voor π(x) (oscillatie x^{½}/|ρ| per nulpunt). Nieuw is de toepassing op S(x): de nulpunten")
P("verschijnen met gewicht A_γ(x) = Σ_{p≤√x} p^{−ρ}/ln(x/p) en amplitude ~ x^{¾}/ln²x (groter dan bij π(x) omdat alle ~√x/ln x lagen meezingen), en de frequenties")
P("in ln x blijven de nulpunten zelf (A_γ varieert traag), wat de Fourier-pieken laten zien.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r28_10.txt', 'w').write('\n'.join(out) + '\n')

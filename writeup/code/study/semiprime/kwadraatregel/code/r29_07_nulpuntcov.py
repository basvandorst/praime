"""Ronde 29, idee 7: komt de positieve kruiscovariantie lagen × rest (28.6) uit de expliciete formule?
Simulatie zonder ruis (code/r29_07_nulpuntcov.c): per venstergrens x de oscillatie O_p(x) = −2 Σ_γ Re[(x/p)^ρ/(ρ ln(x/p))] met de eerste 30 nulpunten,
voor de 24 kleine lagen en de rest (p > 97, p ≤ √x, in drie delen). Laagtelling-oscillatie in venster w = O(x_{w+1}) − O(x_w).
Vergelijking met de gemeten tellingen (results/r28_06_raw27.bin, [10⁸, 5·10⁸), en r29_08_raw_1e9/3e9.bin) met dezelfde aggregatie en lokale detrending
als 28.6b: cov_osc(Σ3..97, rest) tegen cov_gemeten; voorspelde correlatie = cov_osc/√(var_gemeten·var_gemeten); teken, grootte, H-afhankelijkheid."""
import math, os, time, array, struct
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
NL = 27; LAG = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
def load_meas(fn):
    raw = array.array('H'); raw.frombytes(open(fn,'rb').read()); return [raw[l::NL] for l in range(NL)]
def load_osc(fn):
    raw = array.array('d'); raw.frombytes(open(fn,'rb').read()); nb = len(raw)//NL
    cols = [raw[l::NL] for l in range(NL)]
    return [[c[w+1]-c[w] for w in range(nb-1)] for c in cols]   # venstertellingen (oscillerend deel), H = 1e5
def aggregate(cols, f): return [[sum(c[i*f:(i+1)*f]) for i in range(len(c)//f)] for c in cols]
def detrend_local(col, K):
    n = len(col); pref = [0.0]
    for c in col: pref.append(pref[-1] + c)
    return [col[w] - (pref[min(n, w+K+1)] - pref[max(0, w-K)]) / (min(n, w+K+1) - max(0, w-K)) for w in range(n)]
def cov(u, v):
    n = len(u); mu = sum(u)/n; mv = sum(v)/n; return sum((a-mu)*(b-mv) for a, b in zip(u, v)) / (n-1)
P("# Ronde 29 idee 7: kruiscovariantie lagen × rest uit de nulpunten (expliciete formule, 30 nulpunten, zonder ruis) tegen de meting")
P("# oscillatie per laag p in venster [x, x+H): ΔO_p = O_p(x+H) − O_p(x), O_p(x) = −2 Σ_γ Re[(x/p)^ρ/(ρ ln(x/p))]; klein = Σ_{p≤97}, rest = p > 97, p ≤ √x")
ranges = [('[1e8, 5e8)', 'results/r28_06_raw27.bin', 'results/r29_07_osc_1e8.bin', 100),
          ('[1e9, 1.4e9)', 'results/r29_08_raw_1e9.bin', 'results/r29_07_osc_1e9.bin', 100),
          ('[3e9, 3.4e9)', 'results/r29_08_raw_3e9.bin', 'results/r29_07_osc_3e9.bin', 100)]
summary = {}
for label, fm, fo, f0 in ranges:
    if not (os.path.exists(fm) and os.path.exists(fo)): P(f"\n=== {label}: bestand ontbreekt ({fm} / {fo})"); continue
    meas0 = load_meas(fm); osc0 = load_osc(fo)   # meas H0 = 1e3, osc H = 1e5
    P(f"\n=== bereik {label} ===")
    P(f"  {'H':>8} {'n':>5} | {'var_m(klein)':>12} {'var_osc':>9} {'var_m(rest)':>11} {'var_osc':>9} | {'cov_m(k,r)':>10} {'cov_osc':>9} | {'corr_m':>7} {'corr_pred':>9} {'corr_osc':>8} {'se':>6}")
    for H, fm_, fo_ in ((10**5, 100, 1), (3*10**5, 300, 3), (10**6, 1000, 10), (3*10**6, 3000, 30)):
        meas = aggregate(meas0, fm_); osc = aggregate(osc0, fo_); n = min(len(meas[0]), len(osc[0]))
        if n < 20: continue
        K = max(5, min(200, n // 40))
        rm = [detrend_local(c[:n], K) for c in meas]; ro = [detrend_local(c[:n], K) for c in osc]
        km = [sum(rm[l][w] for l in range(24)) for w in range(n)]; rr = [sum(rm[l][w] for l in range(24, 27)) for w in range(n)]
        ko = [sum(ro[l][w] for l in range(24)) for w in range(n)]; roo = [sum(ro[l][w] for l in range(24, 27)) for w in range(n)]
        vmk, vmr, cm = cov(km, km), cov(rr, rr), cov(km, rr); vok, vor, co = cov(ko, ko), cov(roo, roo), cov(ko, roo)
        corr_m = cm / math.sqrt(vmk * vmr); corr_pred = co / math.sqrt(vmk * vmr); corr_osc = co / math.sqrt(vok * vor) if vok * vor > 0 else float('nan')
        P(f"  {H:>8.0e} {n:>5} | {vmk:>12.0f} {vok:>9.1f} {vmr:>11.0f} {vor:>9.0f} | {cm:>10.0f} {co:>9.1f} | {corr_m:>+7.3f} {corr_pred:>+9.3f} {corr_osc:>+8.3f} {1/math.sqrt(n):>6.3f}")
        summary[(label, H)] = (corr_m, corr_pred, co, cm, vok/vmk, vor/vmr)
        if H == 10**6:
            # per laag
            P("    per laag p (H = 10⁶): corr gemeten / voorspeld uit nulpunten: " + ', '.join(f"p={LAG[l]} {cov(rm[l], rr)/math.sqrt(cov(rm[l],rm[l])*vmr):+.3f}/{cov(ro[l], roo)/math.sqrt(cov(rm[l],rm[l])*vmr):+.3f}" for l in (0,1,2,3,5,10,23)))
            # correlatie tussen gemeten residu en oscillatievoorspelling per reeks (is de oscillatie zichtbaar in de meting?)
            P(f"    corr(gemeten rest, osc rest) = {cov(rr, roo)/math.sqrt(vmr*vor):+.3f}, corr(gemeten klein, osc klein) = {cov(km, ko)/math.sqrt(vmk*vok):+.3f}, corr(gemeten klein, osc rest) = {cov(km, roo)/math.sqrt(vmk*vor):+.3f}")
            # restdelen
            names = ['(97,10³]', '(10³,10⁴]', '(10⁴,√x]']
            P("    rest-delen: corr(klein, deel) gemeten / voorspeld: " + ', '.join(f"{names[i]} {cov(km, rm[24+i])/math.sqrt(vmk*cov(rm[24+i],rm[24+i])):+.3f}/{cov(ko, ro[24+i])/math.sqrt(vmk*cov(rm[24+i],rm[24+i])):+.3f}" for i in range(3)))
P("\nLezing (zie r29_p07.md): var_osc/var_m is het aandeel van de nulpunt-oscillatie in de variantie; corr_pred = cov_osc/√(var_m·var_m) is de correlatie die de")
P("oscillatie alléén zou geven als al het overige ruis zonder kruiscorrelatie was; corr_osc = correlatie binnen het ruisloze model (teken en coherentie).")
P("Bekende theorie: expliciete formule (Riemann–von Mangoldt); de laagkoppeling via de gedeelde fasefactor x^{iγ} (verschoven met −γ ln p) is hier de toets.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r29_07.txt', 'w').write('\n'.join(out) + '\n')

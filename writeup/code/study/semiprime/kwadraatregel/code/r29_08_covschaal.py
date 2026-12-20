"""Ronde 29, idee 8: schaal van de kruiscovariantie lagen × rest. Laagtellingen rechtstreeks uit priemen (uint16, H₀ = 1000, 27 kolommen) voor
[10⁸, 5·10⁸) (results/r28_06_raw27.bin), [10⁹, 1,4·10⁹) en [3·10⁹, 3,4·10⁹) (results/r29_08_raw_*.bin, code/r29_08_covschaal.c = r28_06_kruiscov27.c).
Per H = 10³ … 10⁷: corr(Σ_{p≤97}, rest), corr(laag p, rest) voor p = 3, 5, 7, 11, standaardfout 1/√n; nulpunt H* (tekenwissel, log-interpolatie), maximum,
schaling van H* met x; plus de nulpuntvoorspelling van idee 7 (results/r29_07_osc_*.bin, H ≥ 10⁵) ter vergelijking. Detrending: lokaal gemiddelde ±K (als 28.6b)."""
import math, os, time, array
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
NL = 27; LAG = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]
def load_meas(fn):
    raw = array.array('H'); raw.frombytes(open(fn,'rb').read()); return [raw[l::NL] for l in range(NL)]
def load_osc(fn):
    raw = array.array('d'); raw.frombytes(open(fn,'rb').read()); nb = len(raw)//NL; cols = [raw[l::NL] for l in range(NL)]
    return [[c[w+1]-c[w] for w in range(nb-1)] for c in cols]
def aggregate(cols, f): return [[sum(c[i*f:(i+1)*f]) for i in range(len(c)//f)] for c in cols]
def detrend_local(col, K):
    n = len(col); pref = [0.0]
    for c in col: pref.append(pref[-1] + c)
    return [col[w] - (pref[min(n, w+K+1)] - pref[max(0, w-K)]) / (min(n, w+K+1) - max(0, w-K)) for w in range(n)]
def cov(u, v):
    n = len(u); mu = sum(u)/n; mv = sum(v)/n; return sum((a-mu)*(b-mv) for a, b in zip(u, v)) / (n-1)
def corr(u, v): return cov(u, v) / math.sqrt(cov(u, u) * cov(v, v))
P("# Ronde 29 idee 8: schaal van de kruiscovariantie lagen × rest (p > 97) — drie x-bereiken, H = 10³ … 10⁷, lokale detrending ±K")
Hs = [10**3, 2*10**3, 5*10**3, 10**4, 2*10**4, 5*10**4, 10**5, 2*10**5, 5*10**5, 10**6, 2*10**6, 5*10**6, 10**7]
ranges = [('1e8', '[1e8, 5e8)', 'results/r28_06_raw27.bin', 'results/r29_07_osc_1e8.bin'),
          ('1e9', '[1e9, 1.4e9)', 'results/r29_08_raw_1e9.bin', 'results/r29_07_osc_1e9.bin'),
          ('3e9', '[3e9, 3.4e9)', 'results/r29_08_raw_3e9.bin', 'results/r29_07_osc_3e9.bin')]
Hstar = {}; table = {}
for key, label, fm, fo in ranges:
    if not os.path.exists(fm): P(f"\n=== {label}: ontbreekt"); continue
    meas0 = load_meas(fm); osc0 = load_osc(fo) if os.path.exists(fo) else None
    P(f"\n=== bereik {label}: {len(meas0[0])} vensters van 10³; totalen laag 3/5/7 = {sum(meas0[0])}/{sum(meas0[1])}/{sum(meas0[2])}, rest = {sum(meas0[24])+sum(meas0[25])+sum(meas0[26])} ===")
    P(f"  {'H':>7} {'n':>6} {'se':>6} | {'corr(klein,rest)':>16} {'p=3':>7} {'p=5':>7} {'p=7':>7} {'p=11':>7} | {'kruisterm/var':>13} | {'voorsp.(nulpt)':>14}")
    rows = []
    for H in Hs:
        f = H // 1000; meas = aggregate(meas0, f); n = len(meas[0])
        if n < 30: continue
        K = max(5, min(200, n // 40)); rm = [detrend_local(c, K) for c in meas]
        km = [sum(rm[l][w] for l in range(24)) for w in range(n)]; rr = [sum(rm[l][w] for l in range(24, 27)) for w in range(n)]
        tot = [a+b for a, b in zip(km, rr)]; vt = cov(tot, tot); vl = sum(cov(r, r) for r in rm)
        c_kr = corr(km, rr); cps = [corr(rm[i], rr) for i in range(4)]
        pred = ''
        if osc0 is not None and H >= 10**5:
            osc = aggregate(osc0, H // 10**5); no = min(n, len(osc[0])); ro = [detrend_local(c[:no], K) for c in osc]
            ko = [sum(ro[l][w] for l in range(24)) for w in range(no)]; roo = [sum(ro[l][w] for l in range(24, 27)) for w in range(no)]
            pred = f"{cov(ko, roo)/math.sqrt(cov(km[:no], km[:no])*cov(rr[:no], rr[:no])):+.3f}"
        P(f"  {H:>7.0e} {n:>6} {1/math.sqrt(n):>6.3f} | {c_kr:>+16.3f} {cps[0]:>+7.3f} {cps[1]:>+7.3f} {cps[2]:>+7.3f} {cps[3]:>+7.3f} | {(vt-vl)/vt:>+13.3f} | {pred:>14}")
        rows.append((H, c_kr, 1/math.sqrt(n)))
    table[key] = rows
    # lag-controle bij H = 10⁶: corr(klein_w, rest_{w+k}) voor k = 0, 1, 3, 10, 50 — een echte gelijktijdige koppeling zit alleen op k = 0; trend-lekkage blijft bij grote k hangen
    meas = aggregate(meas0, 1000); n = len(meas[0]); K = max(5, min(200, n // 40)); rm = [detrend_local(c, K) for c in meas]
    km = [sum(rm[l][w] for l in range(24)) for w in range(n)]; rr = [sum(rm[l][w] for l in range(24, 27)) for w in range(n)]
    def lagcorr(k): return cov(km[:n-k], rr[k:]) / math.sqrt(cov(km[:n-k], km[:n-k]) * cov(rr[k:], rr[k:]))
    P("  lag-controle H = 10⁶: corr(klein_w, rest_{w+k}) = " + ', '.join(f"k={k}: {lagcorr(k):+.3f}" for k in (0, 1, 3, 10, 50)) + f"  (se {1/math.sqrt(n):.3f})")
    # ook li-detrending in plaats van lokaal gemiddelde (trendvorm uit de li-verwachting per laag is hier niet beschikbaar; gebruik een kwadratische detrending als tweede controle)
    def detrend_poly(col, deg=2):
        m = len(col); xs = [2*w/(m-1) - 1 for w in range(m)]
        G = [[sum(x**(i+j) for x in xs) for j in range(deg+1)] for i in range(deg+1)]; v = [sum(c*x**i for c, x in zip(col, xs)) for i in range(deg+1)]
        A = [row[:] + [v[i]] for i, row in enumerate(G)]
        for c in range(deg+1):
            piv = max(range(c, deg+1), key=lambda r: abs(A[r][c])); A[c], A[piv] = A[piv], A[c]
            for r in range(deg+1):
                if r != c and A[c][c]:
                    fct = A[r][c]/A[c][c]; A[r] = [a - fct*b for a, b in zip(A[r], A[c])]
        co = [A[i][deg+1]/A[i][i] for i in range(deg+1)]
        return [c - sum(co[i]*x**i for i in range(deg+1)) for c, x in zip(col, xs)]
    rq = [detrend_poly(c) for c in meas]; kq = [sum(rq[l][w] for l in range(24)) for w in range(n)]; rq_ = [sum(rq[l][w] for l in range(24, 27)) for w in range(n)]
    P(f"  controle detrending H = 10⁶: lokaal ±{K}: {corr(km, rr):+.3f}; kwadratisch over het hele bereik: {corr(kq, rq_):+.3f}; zonder detrending: {corr([sum(meas[l][w] for l in range(24)) for w in range(n)], [sum(meas[l][w] for l in range(24,27)) for w in range(n)]):+.3f}")
    # nulpunt: eerste tekenwissel van − naar + in corr(klein, rest), log-lineair geïnterpoleerd
    hs = None
    for (H1, c1, _), (H2, c2, _) in zip(rows, rows[1:]):
        if c1 < 0 <= c2:
            hs = math.exp(math.log(H1) + (0 - c1) / (c2 - c1) * (math.log(H2) - math.log(H1))); break
    mx = max(rows, key=lambda r: r[1])
    Hstar[key] = hs
    P(f"  -> tekenwissel H* ≈ {hs:.3g}" if hs else "  -> geen tekenwissel binnen het bereik", f"; maximum corr {mx[1]:+.3f} bij H = {mx[0]:.0e} (se {mx[2]:.3f}); x/H* = {float(key)/hs:.3g}" if hs else '')
# schaling H*
ks = [k for k in Hstar if Hstar[k]]
if len(ks) >= 2:
    xs = [float(k) for k in ks]; hs = [Hstar[k] for k in ks]
    a = (math.log(hs[-1]) - math.log(hs[0])) / (math.log(xs[-1]) - math.log(xs[0]))
    P(f"\nSchaling van het nulpunt: H* = {', '.join(f'{h:.3g}' for h in hs)} bij x = {', '.join(ks)} → H* ∝ x^{a:.2f} (√x zou 0,50 zijn, ln x ≈ 0,0{'' if a < 0.2 else ''}); H*/√x = {', '.join(f'{h/math.sqrt(x):.1f}' for h, x in zip(hs, xs))}, H*/x = {', '.join(f'{h/x:.2e}' for h, x in zip(hs, xs))}")
P("\nLezing: zie r29_p08.md. Kanttekeningen: boven H = 10⁶ minder dan 400 vensters (se ≥ 0,05), bij 10⁷ maar 40 (se 0,16); de nulpuntvoorspelling (idee 7) is alleen voor H ≥ 10⁵ beschikbaar.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r29_08.txt', 'w').write('\n'.join(out) + '\n')

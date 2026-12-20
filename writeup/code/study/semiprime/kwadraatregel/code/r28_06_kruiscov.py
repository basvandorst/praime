"""Ronde 28, idee 6: kruiscovariantie tussen lagen — echt of artefact? Analyse van results/r28_06_raw.bin (code/r28_06_kruiscov.c):
laagtellingen c_p(w) = #{q priem: p·q in venster w} voor p = 3,5,7,11,13,17,19,23, H = 1000 op [10⁸, 5·10⁸), 4·10⁵ vensters;
geaggregeerd tot H = 10⁴, 10⁵, 10⁶. Drie detrendings: (i) li-verwachting E_p(w) = ∫ dt/ln t over [x/p, (x+H)/p) (Simpson), (ii) lokaal gemiddelde
(±K vensters), (iii) kwadratisch polynoom over het hele bereik (zoals 27.10). Toets (a): covariantie bij verschoven vensters (lag k).
Toets (b) is de constructie zelf: de tellingen komen rechtstreeks uit priemen, zonder semipriemzeef."""
import math, os, time, array, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LAG = [3,5,7,11,13,17,19,23]; NL = len(LAG); LO, HI, H0 = 10**8, 5*10**8, 1000
raw = array.array('H'); raw.frombytes(open('results/r28_06_raw.bin','rb').read()); NW0 = len(raw) // NL
cols0 = [raw[l::NL] for l in range(NL)]
P("# Ronde 28 idee 6: kruiscovariantie tussen lagen — rechtstreeks uit priemtellingen (geen semipriemzeef), drie detrendings, verschoven vensters")
P(f"# bereik [{LO:.0e}, {HI:.0e}), H₀ = {H0}, {NW0} vensters; lagen {LAG}; totalen " + ', '.join(f"{sum(c)}" for c in cols0))
def aggregate(cols, f):
    return [[sum(c[i*f:(i+1)*f]) for i in range(len(c)//f)] for c in cols]
def li_window(y0, y1):   # ∫_{y0}^{y1} dt/ln t, Simpson met 4 deelintervallen
    n = 4; h = (y1 - y0) / n; s = 1/math.log(y0) + 1/math.log(y1)
    for i in range(1, n): s += (4 if i % 2 else 2) / math.log(y0 + i*h)
    return s * h / 3
def detrend_li(col, H, p):
    return [c - li_window((LO + w*H)/p, (LO + (w+1)*H)/p) for w, c in enumerate(col)]
def detrend_local(col, K):
    n = len(col); pref = [0.0]
    for c in col: pref.append(pref[-1] + c)
    res = []
    for w in range(n):
        a, b = max(0, w-K), min(n, w+K+1); m = (pref[b]-pref[a]) / (b-a)
        res.append(col[w] - m)
    return res
def detrend_poly(col, deg=2):
    n = len(col); xs = [2*w/(n-1) - 1 for w in range(n)]
    # normaalvergelijkingen
    G = [[sum(x**(i+j) for x in xs) for j in range(deg+1)] for i in range(deg+1)]
    v = [sum(c * x**i for c, x in zip(col, xs)) for i in range(deg+1)]
    A = [row[:] + [v[i]] for i, row in enumerate(G)]
    for c in range(deg+1):
        piv = max(range(c, deg+1), key=lambda r: abs(A[r][c])); A[c], A[piv] = A[piv], A[c]
        for r in range(deg+1):
            if r != c:
                f = A[r][c] / A[c][c]
                for k in range(c, deg+2): A[r][k] -= f * A[c][k]
    beta = [A[i][deg+1] / A[i][i] for i in range(deg+1)]
    return [c - sum(b * x**i for i, b in enumerate(beta)) for c, x in zip(col, xs)]
def cov_lag(u, v, k):
    n = len(u) - k
    if n < 30: return float('nan')
    mu = sum(u[:n]) / n; mv = sum(v[k:k+n]) / n
    return sum((a-mu)*(b-mv) for a, b in zip(u[:n], v[k:k+n])) / (n - 1)
def var(u): return cov_lag(u, u, 0)
pairs = [(0,1),(0,2),(1,2),(0,4),(2,7),(0,7)]   # (3,5),(3,7),(5,7),(3,13),(7,23),(3,23)
for f, H in ((1, 1000), (10, 10**4), (100, 10**5), (1000, 10**6)):
    cols = aggregate(cols0, f) if f > 1 else [list(c) for c in cols0]; n = len(cols[0])
    K = max(5, min(200, n // 40))
    P(f"\n=== H = {H}: {n} vensters; detrendings li / lokaal(±{K}) / kwadratisch ===")
    res = {'li': [detrend_li(cols[l], H, LAG[l]) for l in range(NL)], 'lok': [detrend_local(cols[l], K) for l in range(NL)], 'kwad': [detrend_poly(cols[l]) for l in range(NL)]}
    means = [sum(c)/n for c in cols]
    P("  var/gem per laag: " + ' '.join(f"p={LAG[l]}: " + '/'.join(f"{var(res[d][l])/means[l]:.3f}" for d in ('li','lok','kwad')) for l in range(NL)))
    # kruiscorrelaties bij lag 0 per detrending
    for d in ('li', 'lok', 'kwad'):
        tot = 0.0; cross = 0.0
        sums = [sum(res[d][l][w] for l in range(NL)) for w in range(n)]; vt = var(sums); vl = sum(var(res[d][l]) for l in range(NL)); mt = sum(means)
        P(f"  [{d:>4}] var/gem Σlagen (3..23): totaal {vt/mt:.4f}, som van laagvarianties {vl/mt:.4f}, kruisterm {(vt-vl)/mt:+.4f};  corr(lag 0): " +
          ', '.join(f"({LAG[a]},{LAG[b]}) {cov_lag(res[d][a],res[d][b],0)/math.sqrt(var(res[d][a])*var(res[d][b])):+.3f}" for a, b in pairs))
    # toets (a): verschoven vensters, lags in vensters, voor detrending li en kwad
    lags = [0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500]
    lags = [k for k in lags if k < n // 4]
    for d in ('li', 'kwad'):
        P(f"  [{d:>4}] corr(3,5) per lag k (vensters): " + ' '.join(f"k={k}: {cov_lag(res[d][0],res[d][1],k)/math.sqrt(var(res[d][0])*var(res[d][1])):+.3f}" for k in lags))
        P(f"  [{d:>4}] corr(3,Σrest 5..23) per lag k:  " + ' '.join(f"k={k}: {cov_lag(res[d][0],[sum(res[d][l][w] for l in range(1,NL)) for w in range(n)],k)/math.sqrt(var(res[d][0])*var([sum(res[d][l][w] for l in range(1,NL)) for w in range(n)])):+.3f}" for k in lags))
    # gemiddelde kruiscorrelatie over alle 28 paren, lag 0 en lag 1, li
    cc0 = []; cc1 = []
    for a in range(NL):
        for b in range(a+1, NL):
            sd = math.sqrt(var(res['li'][a]) * var(res['li'][b]))
            cc0.append(cov_lag(res['li'][a], res['li'][b], 0) / sd); cc1.append(cov_lag(res['li'][a], res['li'][b], 1) / sd)
    P(f"  [  li] gemiddelde kruiscorrelatie over 28 paren: lag 0 {sum(cc0)/len(cc0):+.4f} (min {min(cc0):+.3f}, max {max(cc0):+.3f}), lag 1 {sum(cc1)/len(cc1):+.4f}; standaardfout per paar ≈ {1/math.sqrt(n):.4f}")
P("\nLezing: zie r28_p06.md.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r28_06.txt', 'w').write('\n'.join(out) + '\n')

# ---- aanvulling: 24 lagen (p = 3 … 97, results/r28_06_raw24.bin) om de 'lagen 3..97 onderling'-kruisterm van 27.10 met li-detrending te toetsen ----
LAG24 = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]; NL24 = 24
raw24 = array.array('H'); raw24.frombytes(open('results/r28_06_raw24.bin','rb').read()); cols24_0 = [raw24[l::NL24] for l in range(NL24)]
out.append(''); P("=== 24 lagen p = 3 … 97 (zoals 27.10, maar rechtstreeks uit priemen en met li-detrending) ===")
for f, H in ((10, 10**4), (100, 10**5), (1000, 10**6)):
    cols = aggregate(cols24_0, f); n = len(cols[0]); means = [sum(c)/n for c in cols]; mt = sum(means)
    for d in ('li', 'kwad'):
        res = [detrend_li(cols[l], H, LAG24[l]) if d == 'li' else detrend_poly(cols[l]) for l in range(NL24)]
        sums = [sum(res[l][w] for l in range(NL24)) for w in range(n)]; vt = var(sums); vl = sum(var(r) for r in res)
        small = [sum(res[l][w] for l in range(8)) for w in range(n)]; big = [sum(res[l][w] for l in range(8, NL24)) for w in range(n)]
        cs = cov_lag(small, big, 0) / math.sqrt(var(small) * var(big))
        lagcorr = ' '.join(f"k={k}: {cov_lag(small, big, k)/math.sqrt(var(small)*var(big)):+.3f}" for k in (1, 2, 5, 10, 20) if k < n // 4)
        P(f"  H = {H:>7} [{d:>4}] var/gem Σ(3..97) {vt/mt:.4f}, Σ laagvarianties {vl/mt:.4f}, kruisterm {(vt-vl)/mt:+.4f} ({(vt-vl)/vt:+.1%} van de variantie); corr(Σ3..23, Σ29..97) lag 0 {cs:+.3f} (se {1/math.sqrt(n):.3f}); lags {lagcorr}")
P("  27.10 (kwadratisch gedetrend, met semipriemzeef) gaf voor lagen 3..97 onderling: +0,0042 (H = 10³), +0,0185 (10⁵), +0,1092 (10⁶) van var/gem.")
open('results/r28_06.txt', 'w').write('\n'.join(out) + '\n')

# ---- aanvulling 2: 24 lagen + restlaag (p > 97) uit results/r28_06_raw25.bin: de kruisterm lagen × rest van 27.10, nu met lokale en kwadratische detrending ----
raw25 = array.array('H'); raw25.frombytes(open('results/r28_06_raw25.bin','rb').read()); NL25 = 25; cols25_0 = [raw25[l::NL25] for l in range(NL25)]
out.append(''); P("=== 24 lagen + restlaag (p > 97): totaal = alle oneven semipriemen p<q; detrending lokaal gemiddelde (±K) en kwadratisch ===")
P(f"  totalen: Σ lagen 3..97 = {sum(sum(c) for c in cols25_0[:24])}, rest = {sum(cols25_0[24])}, alles = {sum(sum(c) for c in cols25_0)}")
for f, H in ((1, 1000), (10, 10**4), (100, 10**5), (1000, 10**6)):
    cols = aggregate(cols25_0, f) if f > 1 else [list(c) for c in cols25_0]; n = len(cols[0]); K = max(5, min(200, n // 40)); means = [sum(c)/n for c in cols]; mt = sum(means)
    for d in ('lok', 'kwad'):
        if d == 'kwad' and f == 1: continue
        res = [detrend_local(cols[l], K) if d == 'lok' else detrend_poly(cols[l]) for l in range(NL25)]
        tot_ = [sum(res[l][w] for l in range(NL25)) for w in range(n)]; small = [sum(res[l][w] for l in range(24)) for w in range(n)]; rest = res[24]
        vt = var(tot_); vl = sum(var(r) for r in res); vs = var(small); vr = var(rest)
        cs = cov_lag(small, rest, 0) / math.sqrt(vs * vr)
        lagcorr = ' '.join(f"k={k}: {cov_lag(small, rest, k)/math.sqrt(vs*vr):+.3f}" for k in (1, 2, 5, 10, 20, 50) if k < n // 4)
        P(f"  H = {H:>7} [{d:>4}] var/gem alles {vt/mt:.4f} | Σ laagvarianties {vl/mt:.4f}, kruisterm {(vt-vl)/mt:+.4f} ({(vt-vl)/vt:+.1%}) | lagen 3..97 {vs/sum(means[:24]):.4f}, rest {vr/means[24]:.4f} | corr(Σ3..97, rest) lag 0 {cs:+.3f} (se {1/math.sqrt(n):.3f}); lags {lagcorr}")
P("  27.10 (kwadratisch, semipriemzeef, bereik a): var/gem totaal 0,539 / 0,504 / 0,478 / 0,480 en kruisterm −0,079 / −0,012 / +0,069 / +0,180 bij H = 10³ / 10⁴ / 10⁵ / 10⁶.")
open('results/r28_06.txt', 'w').write('\n'.join(out) + '\n')

"""Ronde 27, idee 10: lange dracht uit lagen. Analyse van results/r27_10_raw_{a,b}.txt (code/r27_10_lagenvariantie.c):
venstertellingen per kleinste priem p (lagen 3..97 en rest), kwadratisch gedetrend; Var_totaal = Σ_p Var_p + 2 Σ_{p<p'} Cov_{pp'};
Montgomery–Soundararajan per laag: var/gem_p = (ln(X/H) − B)/ln(X/p) voor H/p ≥ 1 (B = γ + ln 2π), ≈ 1 (Bernoulli) voor H/p < 1."""
import math, os, time, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
LAG = [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]; NL = 26
Bc = 0.5772156649 + math.log(2 * math.pi)
def li(x):
    if x < 3: return 0.0
    L = math.log(x); return x / L * (1 + 1 / L + 2 / L ** 2)
def parse(fn):
    blocks = {}; cur = None
    for line in open(fn):
        f = line.split()
        if f[0] == 'LO': LO, HI = int(f[1]), int(f[3])
        elif f[0] == 'H': cur = int(f[1]); blocks[cur] = {'n': int(f[3]), 'S2': {}}
        elif f[0] in ('S1', 'St', 'Stt', 'Tk'): blocks[cur][f[0]] = [float(v) for v in f[1:]]
        elif f[0] == 'S2': a = int(f[1]); blocks[cur]['S2'][a] = [float(v) for v in f[2:]]
        elif f[0] == 'Stk': a = int(f[1]); blocks[cur].setdefault('Stk', {})[a] = [float(v) for v in f[2:]]
    return LO, HI, blocks
def solve(G, b):
    n = len(G); A = [row[:] + [b[i]] for i, row in enumerate(G)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(A[r][c])); A[c], A[piv] = A[piv], A[c]
        for r in range(n):
            if r != c:
                f = A[r][c] / A[c][c]
                for k in range(c, n + 1): A[r][k] -= f * A[c][k]
    return [A[i][n] / A[i][i] for i in range(n)]
def inv3(G):
    a, b, c, d, e, f, g, h, i = G[0][0], G[0][1], G[0][2], G[1][0], G[1][1], G[1][2], G[2][0], G[2][1], G[2][2]
    A = e * i - f * h; B = -(d * i - f * g); C = d * h - e * g; D = -(b * i - c * h); E = a * i - c * g; F = -(a * h - b * g)
    Gg = b * f - c * e; Hh = -(a * f - c * d); I = a * e - b * d; det = a * A + b * B + c * C
    return [[A / det, D / det, Gg / det], [B / det, E / det, Hh / det], [C / det, F / det, I / det]]
def analyse(fn, label, deg=2):
    LO, HI, blocks = parse(fn); X = math.sqrt(LO * HI); lnX = math.log(X)
    PR = [p for p in priemen(int(math.sqrt(HI)) + 1) if p > 97]
    P(f"\n=== {label}: [{LO:.1e}, {HI:.1e}), X = {X:.2e}, ln X = {lnX:.2f}; detrending polynoom graad {deg}")
    P(f"  {'H':>8} {'vensters':>8} | {'var/gem tot':>11} {'Σ lagen/gem':>11} {'kruis/gem':>9} {'MS-lagen':>9} | {'laag 3':>7} {'MS':>6} {'laag 7':>7} {'MS':>6} {'laag 97':>7} {'MS':>6} {'rest':>7} {'MS':>6} | sterkste kruiscorr")
    rows = []
    for Hh in sorted(blocks):
        bl = blocks[Hh]; n = bl['n']
        if n < 50: continue
        # normaalvergelijkingen op t = 0..n-1 (gecentreerd voor conditie): gebruik t direct met Σt^k exact
        Tk = bl['Tk']; G = [[Tk[i + j] for j in range(deg + 1)] for i in range(deg + 1)]
        v = [bl['Stk'][a][:deg + 1] for a in range(NL)]
        beta = [solve(G, v[a]) for a in range(NL)]
        def S2(a, b):
            if a > b: a, b = b, a
            return bl['S2'][a][b - a]
        def cov(a, b):
            q = sum(beta[a][i] * v[b][i] for i in range(deg + 1))   # β_a·(Xᵀc_b) = c_aᵀ X (XᵀX)⁻¹ Xᵀ c_b
            return (S2(a, b) - q) / (n - deg - 1)
        mean = [bl['S1'][a] / n for a in range(NL)]
        var = [cov(a, a) for a in range(NL)]
        tot_var = var[25]; tot_mean = mean[25]
        sum_layers = sum(var[a] for a in range(25))
        cross = sum(2 * cov(a, b) for a in range(25) for b in range(a + 1, 25))
        # MS per laag
        def ms(p):
            h = Hh / p
            if h < 1: return 1.0
            return max(0.0, (math.log(X / Hh) - Bc) / math.log(X / p))
        ms_l = [ms(p) for p in LAG]
        # rest: gewogen over p > 97 met li-gewichten μ_p ∝ 1/(p ln(X/p))
        wr = [(1 / (p * math.log(X / p)), ms(p)) for p in PR]; ms_rest = sum(w * m for w, m in wr) / sum(w for w, _ in wr)
        ms_tot = (sum(mean[a] * ms_l[a] for a in range(24)) + mean[24] * ms_rest) / tot_mean
        # sterkste kruiscorrelatie
        best = max(((cov(a, b) / math.sqrt(var[a] * var[b]), a, b) for a in range(25) for b in range(a + 1, 25)), key=lambda t: abs(t[0]))
        name = lambda a: str(LAG[a]) if a < 24 else 'rest'
        rows.append((Hh, tot_var / tot_mean, sum_layers / tot_mean, cross / tot_mean, ms_tot))
        if Hh in (1000, 100000, 1000000) and deg == 2:
            small_small = sum(2 * cov(a, b) for a in range(24) for b in range(a + 1, 24)); small_rest = sum(2 * cov(a, 24) for a in range(24))
            top = sorted(((2 * cov(a, b), a, b) for a in range(25) for b in range(a + 1, 25)), key=lambda t: -abs(t[0]))[:5]
            P(f"      kruisterm H = {Hh}: lagen 3..97 onderling {small_small/tot_mean:+.4f}, lagen × rest {small_rest/tot_mean:+.4f}; grootste bijdragen (2cov/gem): " + ', '.join(f"({name(a)},{name(b)}) {c/tot_mean:+.4f}" for c, a, b in top))
            # correlatie tussen som kleine lagen en rest
            cs = sum(cov(a, b) for a in range(24) for b in range(24)); cr = sum(cov(a, 24) for a in range(24))
            P(f"      corr(som lagen 3..97, rest) = {cr/math.sqrt(cs*var[24]):+.4f}; var/gem van som lagen 3..97 = {cs/sum(mean[:24]):.4f}")
        P(f"  {Hh:>8} {n:>8} | {tot_var/tot_mean:>11.4f} {sum_layers/tot_mean:>11.4f} {cross/tot_mean:>+9.4f} {ms_tot:>9.4f} | {var[0]/mean[0]:>7.3f} {ms_l[0]:>6.3f} {var[2]/mean[2]:>7.3f} {ms_l[2]:>6.3f} {var[23]/mean[23]:>7.3f} {ms_l[23]:>6.3f} {var[24]/mean[24]:>7.3f} {ms_rest:>6.3f} | {best[0]:+.3f} ({name(best[1])},{name(best[2])})")
    # hellingen per e-voud in H (ln H), over H met ≥ 400 vensters
    sel = [r for r in rows if r[0] <= 300000]
    def beta(idx):
        xs = [math.log(r[0]) for r in sel]; ys = [r[idx] for r in sel]; mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
        return -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    P(f"  helling β = −d(var/gem)/d ln H over H = 10³ … 3·10⁵: totaal {beta(1):.4f}, lagen alleen {beta(2):.4f}, kruisterm {beta(3):+.4f}, MS-lagenvoorspelling {beta(4):.4f}; priemen (26.9) ≈ 0,050–0,055")
    return rows
P("# Ronde 27 idee 10: lange dracht uit lagen — Var_totaal = Σ_p Var_p + 2Σ Cov_pp' (kwadratisch gedetrend), met Montgomery–Soundararajan per laag (B = γ + ln 2π = 2,415)")
ra = analyse('results/r27_10_raw_a.txt', 'bereik a', 2); rb = analyse('results/r27_10_raw_b.txt', 'bereik b', 2)
ra4 = analyse('results/r27_10_raw_a.txt', 'bereik a', 4); rb4 = analyse('results/r27_10_raw_b.txt', 'bereik b', 4)
P("\nvergelijking graad 2 / graad 4 (kruisterm/gem): " + '; '.join(f"H={r2[0]}: {r2[3]:+.4f}/{r4[3]:+.4f}" for r2, r4 in zip(ra, ra4)) + " (bereik a)")
P("                                                " + '; '.join(f"H={r2[0]}: {r2[3]:+.4f}/{r4[3]:+.4f}" for r2, r4 in zip(rb, rb4)) + " (bereik b)")
P("\nLezing: zie r27_p10.md. Kanttekening: kwadratische detrending (26.9: betrouwbaar tot H ≈ 2·10⁵ bij dit bereik); bij H ≥ 3·10⁵ < 1400 vensters; de MS-formule per laag is")
P("alleen asymptotisch (H/p ≫ 1) en de overgang naar Bernoulli (H/p < 1) is hier een stap; de rest-laag (p > 97) is een mengsel. Bekende theorie: Montgomery–Soundararajan 2004; nieuw is de laagontbinding tot 10⁹.")
P(f"\nrekentijd analyse {time.time()-t0:.1f} s")
open('results/r27_10.txt', 'w').write('\n'.join(out) + '\n')

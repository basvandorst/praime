"""Ronde 25, idee 6: Hardy–Littlewood-k-tupel-heuristiek voor semipriem-constellaties (m + h_i = p_i·q_i, alle oneven semipriemen p<q).
Breidt S₂, S₃ (ronde 23.7) uit naar willekeurige offsetpatronen h = (h_1..h_k) en toewijzingen van kleinste priemen (p_1..p_k):
  geldig ⇔ voor i≠j: p_j | (h_i − h_j) ⇒ p_i = p_j (anders zou q_i door p_j deelbaar zijn); gelijke p's eisen p | (h_i − h_j) (CRT-consistent).
  Singuliere reeks: S = 2^k ∏_{ℓ oneven} F(ℓ)/(1 − 1/ℓ)^k met F(ℓ) = 1 − ω_h(ℓ)/ℓ (ω_h = #verschillende residuen −h_i mod ℓ) voor ℓ ∉ P,
  en voor ℓ = p ∈ P: F(ℓ) = 1 − ω_A(ℓ)/ℓ met ω_A = #verschillende residuen (h_i − h_a)/ℓ mod ℓ over de leden i met p_i = ℓ (q_i ≢ 0 mod ℓ); de
  overige leden zijn dan automatisch ≢ 0 mod ℓ. Voor k = 2, 3 reproduceert dit 4C₂∏(p−1)/(p−2) en 18C₃∏(ℓ−1)/(ℓ−3) van 23.7.
  Verwachting: T = Σ_{toewijzingen} S(P) Σ_{m ≡ m₀ (mod 2·lcm P), m ≤ X} ∏ 1/ln q_i  met q_i = (m+h_i)/p_i > p_i.
Bekende theorie: Hardy–Littlewood 1923 (k-tupels van lineaire vormen); nieuw is de toepassing op semipriem-reeksen van lengte 4 en 5 en de maximale-reeks-telling."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
from r19_common import semipriemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
S = semipriemen(LIM); idx = {m: (p, q) for m, p, q in S}; ms = [m for m, _, _ in S]
sm = set(ms)
# --- tellingen ---
def count_pattern(h):
    return sum(1 for m in ms if all((m + x) in sm for x in h[1:]))
runs = {}; L = 1
for a, b in zip(ms, ms[1:]):
    if b - a == 2: L += 1
    else: runs[L] = runs.get(L, 0) + 1; L = 1
runs[L] = runs.get(L, 0) + 1
P(f"oneven semipriemen p·q ≤ {LIM}: {len(S)}; maximale reeksen per lengte: " + ', '.join(f"{k}: {runs.get(k,0)}" for k in range(1, 9)))
PR = priemen(200000); ODD = [l for l in PR if l > 2]
LOG = {}
def ln(x):
    v = LOG.get(x)
    if v is None: v = LOG[x] = math.log(x)
    return v
def omega(h, l):
    return len({(-x) % l for x in h})
def singular(h, assign):
    """S voor patroon h met toewijzing assign (lijst p_i)."""
    k = len(h); Pset = set(assign); s = 2.0 ** k
    for l in ODD:
        base = (1 - 1 / l) ** k
        if l in Pset:
            A = [h[i] for i in range(k) if assign[i] == l]
            om = len({((x - A[0]) // l) % l for x in A})
            F = 1 - om / l
        else:
            F = 1 - omega(h, l) / l
        s *= F / base
    return s
def generic_product(h):
    """2^k ∏ over ℓ met ω_h(ℓ) < ℓ van (1−ω_h/ℓ)/(1−1/ℓ)^k; ℓ met ω_h(ℓ) = ℓ moeten in P zitten (teruggegeven)."""
    k = len(h); s = 2.0 ** k; forced = []
    for l in ODD:
        om = omega(h, l)
        if om == l: forced.append(l); continue
        s *= (1 - om / l) / (1 - 1 / l) ** k
    return s, forced
def S_fast(h, assign, gen, forced):
    k = len(h); s = gen
    for l in set(assign):
        A = [h[i] for i in range(k) if assign[i] == l]
        om = len({((x - A[0]) // l) % l for x in A})
        F = 1 - om / l
        if l in forced: s *= F / (1 - 1 / l) ** k
        else: s *= F / (1 - omega(h, l) / l)
    return s
def crt(res, mods):
    """x ≡ res_i mod mods_i (paarsgewijs coprime), geeft (x, M)."""
    x, M = 0, 1
    for r, m in zip(res, mods):
        # x + M*t ≡ r mod m
        t = ((r - x) * pow(M, -1, m)) % m; x += M * t; M *= m
    return x % M, M
B_SPEC = 50
def rho_G_table(X, B):
    """ρ_G(n) per oneven geheel getal: dichtheid van semipriemen p·q met B < p < q, ρ_G(n) = 2 Σ_{B<p≤√n} 1/(p ln(n/p)); rooster met stap 256."""
    ps = [p for p in ODD if p > B and p * p <= X + 64]
    grid = {}
    for n in range(256, X + 512, 256):
        s = 0.0
        for p in ps:
            if p * p > n: break
            s += 1 / (p * math.log(n / p))
        grid[n] = 2 * s
    return grid
def rho_G(n, grid):
    a = (n // 256) * 256; b = a + 256
    if a < 256: a = 256; b = 512
    return grid[a] + (grid[b] - grid[a]) * (n - a) / 256
def f0G(l, n, B):
    """aandeel klasse 0 mod ℓ onder generieke semipriemen bij n: (1/(ℓ ln(n/ℓ))) / (ρ_G(n)/2), ℓ > B, n/ℓ > B."""
    if n / l <= B: return 0.0
    ps = [p for p in ODD if p > B and p * p <= n]
    tot = sum(1 / (p * math.log(n / p)) for p in ps)
    return (1 / (l * math.log(n / l))) / tot if tot > 0 else 0.0
def hl_pattern(h, X, B=B_SPEC, verbose=False):
    """Hybride HL: leden met kleinste priem ≤ B expliciet (toewijzing + CRT), leden met p > B generiek (dichtheid ρ_G, klasse-0-fractie f₀ᴳ voor ℓ > B)."""
    k = len(h); spec = [p for p in ODD if p <= B]
    grid = rho_G_table(X, B); n_ref = 2 * X // 3
    # deel 2 van S: ∏_{B<ℓ≤Lmax} factor(ℓ | masker) met masker = welke leden specifiek zijn
    big = [l for l in ODD if l > B]
    f0 = {l: f0G(l, n_ref, B) for l in big}
    S_big = {}
    maxd = max(abs(a - b) for a in h for b in h)
    for mask in range(1 << k):
        s = 1.0
        for l in big:
            if l > 100000: break
            on = []; off = []
            for i in range(k):
                if (mask >> i) & 1: on.append(0.0); off.append(l / (l - 1))
                else: on.append(l * f0[l]); off.append(l * (1 - f0[l]) / (l - 1))
            if l > maxd:   # alle residuen −h_i verschillend: gesloten vorm
                prod_off = 1.0
                for x in off: prod_off *= x
                tot = (l - k) * prod_off
                for i in range(k):
                    t = on[i]
                    for j in range(k):
                        if j != i: t *= off[j]
                    tot += t
            else:
                tot = 0.0
                for r in range(l):
                    w = 1.0
                    for i in range(k):
                        w *= on[i] if (r + h[i]) % l == 0 else off[i]
                    tot += w
            s *= tot / l
        S_big[mask] = s
    total = 0.0; n_assign = 0; per_p = {}; n_terms = 0
    def S_small(assign):
        s = 1.0
        for l in spec:
            A = [i for i in range(k) if assign[i] == l]
            if A:
                om = len({((h[i] - h[A[0]]) // l) % l for i in A})
                s *= (1 - om / l) / (1 - 1 / l) ** len(A) * (l / (l - 1)) ** (k - len(A))
            else:
                s *= (1 - omega(h, l) / l) * (l / (l - 1)) ** k
        return s
    def rec(i, assign):
        nonlocal total, n_assign, n_terms
        if i == k:
            specs = [(j, assign[j]) for j in range(k) if assign[j] is not None]
            mask = sum(1 << j for j, _ in specs)
            mods = []; res = []
            for p in sorted({p for _, p in specs}):
                j = next(j for j, pp in specs if pp == p); mods.append(p); res.append((-h[j]) % p)
            if mods: m0, M = crt(res, mods)
            else: m0, M = 0, 1
            if m0 % 2 == 0: m0 += M
            M2 = 2 * M
            if m0 > X: return
            Sv = S_small(assign) * S_big[mask] * 2.0 ** len(specs)
            acc = 0.0; m = m0
            while m <= X:
                ok = True; prod = 1.0
                for j in range(k):
                    if assign[j] is None:
                        prod *= rho_G(m + h[j], grid)
                    else:
                        q = (m + h[j]) // assign[j]
                        if q <= assign[j]: ok = False; break
                        prod *= 1 / ln(q)
                if ok: acc += prod
                m += M2; n_terms += 1
            v = Sv * acc; total += v; n_assign += 1
            key = tuple(sorted({p for _, p in specs})) + (('G',) if len(specs) < k else ())
            per_p[key] = per_p.get(key, 0.0) + v
            return
        for p in spec + [None]:
            ok = True
            for j in range(i):
                d = h[i] - h[j]
                if p is not None and assign[j] == p:
                    if d % p: ok = False; break
                else:
                    if (p is not None and d % p == 0) or (assign[j] is not None and d % assign[j] == 0): ok = False; break
            if not ok: continue
            assign.append(p); rec(i + 1, assign); assign.pop()
    rec(0, [])
    if verbose: P(f"   [{h}: {n_assign} toewijzingen, {n_terms} m-termen]")
    return total, n_assign, per_p
# --- controle tegen 23.7: tweelingen en drietallen ---
P(f"\nSinguliere-reeks-controle: patroon (0,2) met P = (3,5): nieuw {singular((0,2),[3,5]):.4f} tegen 4C₂·2·(4/3) = {4*0.660162*2*4/3:.4f}; (0,2,4) met P = (5,3,7): nieuw {singular((0,2,4),[5,3,7]):.4f} tegen 18C₃·(4/2)(6/4) = {18*0.635166*2*1.5:.4f} (C₃ = 0,635166)")
for Bv in (20, 50):
    tv, nav, _ = hl_pattern((0, 2), LIM, B=Bv); P(f"B-gevoeligheid tweelingen: B = {Bv}: HL {tv:.0f} ({nav} toewijzingen) tegen echt {len([m for m in ms if m+2 in sm])} en volledig-expliciet 23.7: 17 579")
patterns = [((0, 2), 'tweeling'), ((0, 2, 4), 'drietal (reeks 3)'), ((0, 2, 6), 'patroon (0,2,6)'), ((0, 4, 6), 'patroon (0,4,6)'), ((0, 6), 'paar h=6'),
            ((0, 2, 4, 6), 'reeks 4'), ((0, 2, 4, 6, 8), 'reeks 5')]
res = {}
P(f"\n{'patroon':<20} {'echt':>7} {'HL':>9} {'echt/HL':>8} {'toewijzingen':>12}  tijd")
for h, naam in patterns:
    t1 = time.time(); real = count_pattern(h); hl, na, per_p = hl_pattern(h, LIM)
    res[h] = (real, hl, per_p)
    P(f"{naam:<20} {real:>7} {hl:>9.0f} {real/hl:>8.3f} {na:>12}  {time.time()-t1:.1f} s")
# maximale reeksen uit tupeltellingen: max_L = T_L − 2 T_{L+1} + T_{L+2}
T = {2: res[(0,2)], 3: res[(0,2,4)], 4: res[(0,2,4,6)], 5: res[(0,2,4,6,8)]}
P("\nMaximale reeksen (lengte L) uit tupeltellingen: max_L = T_L − 2·T_{L+1} + T_{L+2}; echt uit de reekstelling")
for Lr in (2, 3):
    e = T[Lr][0] - 2 * T[Lr+1][0] + T[Lr+2][0]; hv = T[Lr][1] - 2 * T[Lr+1][1] + T[Lr+2][1]
    P(f"  L = {Lr}: uit tupels echt {e} (reekstelling {runs.get(Lr,0)}), HL {hv:.0f}, verh. {runs.get(Lr,0)/hv:.3f}")
P(f"  L = 4: T₄ − 2T₅ = echt {T[4][0]-2*T[5][0]} + T₆; reekstelling {runs.get(4,0)}; HL T₄ − 2T₅ = {T[4][1]-2*T[5][1]:.0f} (+T₆ ≈ {runs.get(6,0)+2*runs.get(7,0)+3*runs.get(8,0)} echt)")
# waar breekt het: reeksen ≥ 6 via verhoudingen T_{k+1}/T_k
P("\nVerhoudingen T_{k+1}/T_k (echt | HL): " + '; '.join(f"T{k+1}/T{k}: {T[k+1][0]/T[k][0]:.3f} | {T[k+1][1]/T[k][1]:.3f}" for k in (2, 3, 4)))
tup6 = sum((Lx - 5) * c for Lx, c in runs.items() if Lx >= 6)
P(f"6-tupels echt: {tup6} (reeksen ≥ 6: {sum(c for Lx, c in runs.items() if Lx >= 6)}); HL-extrapolatie met de laatste verhouding: {T[5][1]*T[5][1]/T[4][1]:.0f}")
# bijdrage per kleinste-priem-verzameling voor reeks 4 en 5
for h in ((0,2,4,6), (0,2,4,6,8)):
    per_p = res[h][2]; top = sorted(per_p.items(), key=lambda kv: -kv[1])[:6]
    P(f"grootste bijdragen reeks {len(h)} (verzameling kleinste priemen → HL): " + '; '.join(f"{k}: {v:.0f}" for k, v in top))
# puzzelrijen
P("\nPuzzelrijen in patronen: " + '; '.join(f"{m}: " + ','.join(naam for h, naam in patterns if all((m + x) in sm for x in h)) for m in (15, 21, 39, 65, 91, 115, 209)))
P("Reeks 91, 93, 95 = 7·13, 3·31, 5·19: toewijzing (7,3,5), S₃ = " + f"{singular((0,2,4),[7,3,5]):.3f}")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r25_06.txt', 'w').write('\n'.join(out) + '\n')

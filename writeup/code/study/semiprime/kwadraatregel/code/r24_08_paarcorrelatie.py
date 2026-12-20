"""Ronde 24, idee 8: paarcorrelatie van oneven semipriemen g(h) = #{m, m+h beide oneven semipriem ≤ 3·10⁵} / onafhankelijk, h = 2 … 60,
met Hardy–Littlewood-voorspelling per h via de singuliere reeks van 23.7, uitgebreid: (i) p ≠ p' met p, p' ∤ h: S_h(p,p') = 4C₂·(p−1)/(p−2)·(p'−1)/(p'−2)·∏_{ℓ|h, ℓ oneven, ℓ∉{p,p'}}(ℓ−1)/(ℓ−2)
(ω(ℓ) = 1 als ℓ | h: de twee vormen vallen dan samen), gesommeerd over q ≡ −h p⁻¹ (mod p'); (ii) de DIAGONAAL p = p' | h: m = pq, m+h = p(q + h/p), een priempaar met verschil h/p,
HL-tweelingvorm 2C₂·∏_{ℓ|h/p}(ℓ−1)/(ℓ−2)·2Σ_{q oneven} 1/(ln q ln(q+h/p)). Vergelijking met de gatvoorkeuren 2 : 6 : 12 van 19.8. Bekend: HL k-tupel (1923); nieuw: de h-afhankelijkheid voor semipriemen."""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
from r14_common import priemen
from r19_common import semipriemen
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
LIM = 300000
S = semipriemen(LIM); ms = [m for m, _, _ in S]; idx = {m: (p, q) for m, p, q in S}; Nn = len(S)
I = 0
for m in ms: I |= 1 << (m >> 1)
rho = Nn / (LIM / 2)
PR = priemen(2000000); C2 = 1.0
for l in PR:
    if l >= 3: C2 *= 1 - 1 / (l - 1) ** 2
small = [p for p in priemen(int(LIM ** 0.5) + 1) if p > 2]
LOG = {}
def ln(x):
    v = LOG.get(x)
    if v is None: v = LOG[x] = math.log(x)
    return v
def oddfac(h):
    f = []; x = h
    while x % 2 == 0: x //= 2
    d = 3
    while d * d <= x:
        if x % d == 0:
            f.append(d)
            while x % d == 0: x //= d
        d += 2
    if x > 1: f.append(x)
    return f
def hl_off(h):
    fh = oddfac(h); tot = 0.0
    for p in small:
        if h % p == 0: continue
        for pp in small:
            if pp == p or h % pp == 0: continue
            r0 = (-h * pow(p, -1, pp)) % pp
            q = r0 if r0 % 2 == 1 else r0 + pp
            Sv = 4 * C2 * (p - 1) / (p - 2) * (pp - 1) / (pp - 2)
            for l in fh: Sv *= (l - 1) / (l - 2)
            acc = 0.0; top = LIM - h
            while p * q <= top:
                if q > p:
                    qq = (p * q + h) // pp
                    if qq > pp: acc += 1 / (ln(q) * ln(qq))
                q += 2 * pp
            tot += Sv * acc
    return tot
def hl_diag(h):
    tot = 0.0; parts = {}
    for p in small:
        if h % p: continue
        g = h // p
        if g % 2: continue
        Sv = 2 * C2
        for l in oddfac(g): Sv *= (l - 1) / (l - 2)
        acc = 0.0; q = p + 2; top = (LIM - h) // p
        while q <= top:
            acc += 1 / (ln(q) * ln(q + g)); q += 2
        parts[p] = Sv * 2 * acc; tot += parts[p]
    return tot, parts
P(f"oneven semipriemen p·q ≤ {LIM}: {Nn}, dichtheid onder oneven getallen ρ = {rho:.5f}; onafhankelijk: E₀ ≈ N²/(LIM/2) = {Nn*Nn/(LIM/2):.0f} paren per h")
P(f"C₂ = {C2:.6f}")
P(f"\n{'h':>3} {'gemeten':>8} {'g=gem/E₀':>9} | {'HL off-diag':>11} {'HL diag (p|h)':>13} {'HL totaal':>9} {'gem/HL':>7} | {'wielfactor ∏(ℓ−1)/(ℓ−2)':>24}  diag-aandeel  (diag per p)")
rows = []
for h in range(2, 61, 2):
    k = h >> 1
    cnt = (I & (I >> k)).bit_count()
    E0 = Nn * (Nn - sum(1 for m in ms if m > LIM - h)) / (LIM / 2)
    off = hl_off(h); dg, parts = hl_diag(h); hl = off + dg
    wf = 1.0
    for l in oddfac(h): wf *= (l - 1) / (l - 2)
    rows.append((h, cnt, cnt / E0, off, dg, hl))
    P(f"{h:>3} {cnt:>8} {cnt/E0:>9.3f} | {off:>11.0f} {dg:>13.0f} {hl:>9.0f} {cnt/hl:>7.3f} | {wf:>24.3f}  {dg/hl:>8.3f}      " + ', '.join(f"{p}: {v:.0f}" for p, v in sorted(parts.items())[:4]))
P("\nLezing. Zonder diagonaal zou g(h) alleen de wielfactor ∏_{ℓ|h}(ℓ−1)/(ℓ−2) dragen (zoals priemparen); de diagonaal p | h voegt de priemparen (q, q + h/p) binnen één laag toe en is")
P("groot voor h = 6, 12, 18, 30 (p = 3: tweelingpriemen 3q, 3q+6) — dat is de gat-6-voorkeur van 19.8. Tweelingen (h = 2) hebben geen diagonaal (p | 2 onmogelijk).")
g2 = next(r for r in rows if r[0] == 2); g6 = next(r for r in rows if r[0] == 6); g12 = next(r for r in rows if r[0] == 12)
P(f"Verhoudingen g(6)/g(2) = {g6[2]/g2[2]:.3f} (HL {g6[5]/g2[5]*g2[1]/g2[1]:.3f} → {g6[5]/g2[5]:.3f} in aantallen), g(12)/g(2) = {g12[2]/g2[2]:.3f} (HL {g12[5]/g2[5]:.3f}); 19.8 gaf gatfrequenties 2 : 6 op 0,93 : 1,17 van geometrisch.")
P(f"gemiddelde |gemeten/HL − 1| over h = 2 … 60: {sum(abs(r[1]/r[5]-1) for r in rows)/len(rows):.3f}; grootste afwijking bij h = {max(rows, key=lambda r: abs(r[1]/r[5]-1))[0]}")
# puzzelrijen: buren binnen 60
P("\nPuzzelrijen: semipriem-buren m+h (h ≤ 60, beide richtingen):")
for m in (15, 21, 39, 65, 91, 115, 209):
    nb = [h for h in range(-60, 61, 2) if h and (m + h) in idx]
    P(f"  m = {m}: h ∈ {nb}")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r24_08.txt', 'w').write('\n'.join(out) + '\n')

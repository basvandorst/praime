"""Ronde 18, idee 10: verdeling van θ = ½ ln(q/p) langs de hyperbool, m ∈ [M, 2M], versus dichtheid ∝ 1/(ln p · ln q)."""
import math, time
t0 = time.time()
def primes(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(3, n + 1) if s[i]]
LIM = 300000; P = primes(LIM // 3)
S = sorted((p * q, p, q) for i, p in enumerate(P) for q in P[i+1:] if p * q <= LIM)
PUZ = {15, 21, 39, 65, 91, 115, 209}
out = [f"Ronde 18, idee 10: θ-verdeling van oneven semipriemen m ∈ [M, 2M] versus voorspelling: echte priemen p, q-dichtheid 1/ln q (continuüm-model voor p, dp/ln p, faalt bij p = 3, 5, 7: zie r18_10_continuum)"]
def voorspel(M, randen):
    """verwacht aantal per θ-bak: som over echte priemen p (discreet, want p = 3, 5, 7 dragen veel massa) van het aantal priemen q
    in [max(p+1, M/p), 2M/p); in θ-maat (θ = ½ ln(q/p), dq = 2q dθ) is de q-dichtheid 2q/ln q — continuüm-model alleen voor q."""
    tot = [0.0] * (len(randen) - 1)
    for p in P:
        if p * p >= 2 * M: break
        for b in range(len(randen) - 1):
            lo, hi = randen[b], randen[b+1]; acc = 0.0
            for k in range(40):
                th = lo + (hi - lo) * (k + 0.5) / 40; q = p * math.exp(2 * th)
                if q <= p or q < M / p or q >= 2 * M / p: continue
                acc += 2 * q / math.log(q) * (hi - lo) / 40
            tot[b] += acc
    return tot
for M in (10**3, 10**4, 10**5):
    sel = [(m, p, q) for m, p, q in S if M <= m < 2 * M]
    TH = [0.5 * math.log(q / p) for m, p, q in sel]
    thmax = 0.5 * math.log((2 * M / 3) / 3)   # p = 3, q = 2M/3
    K = 20; randen = [thmax * k / K for k in range(K + 1)]
    tel = [0] * K
    for th in TH: tel[min(int(th / thmax * K), K - 1)] += 1
    vp = voorspel(M, randen); sch = sum(tel) / sum(vp); vp = [v * sch for v in vp]
    chi = sum((t - v) ** 2 / v for t, v in zip(tel, vp) if v > 0)
    relfout = max(abs(t - v) / v for t, v in zip(tel, vp) if v >= 5)
    out.append(f"\nM = {M}: n = {len(sel)} semipriemen, θ_max = {thmax:.3f}, 20 bakken, χ² = {chi:.1f} (19 vg), max rel. fout (bakken ≥ 5 verwacht) {relfout:.2f}")
    out.append("bak  θ-interval      geteld  voorspeld  verhouding")
    for b in range(K):
        out.append(f"{b:3d}  [{randen[b]:.2f},{randen[b+1]:.2f})  {tel[b]:6d}  {vp[b]:9.1f}  {tel[b]/vp[b] if vp[b] else float('nan'):.2f}")
    cum = 0; mediaan = None
    for b in range(K):
        cum += tel[b]
        if mediaan is None and cum >= len(sel) / 2: mediaan = (randen[b] + randen[b+1]) / 2
    klein = sum(1 for m, p, q in sel if p <= 7) / len(sel); gebal = sum(1 for th in TH if th < 0.5) / len(sel)
    out.append(f"massa: mediaan θ ≈ {mediaan:.2f} (θ_max {thmax:.2f}); aandeel p ≤ 7: {klein:.1%}; aandeel gebalanceerd q/p < e (θ<0,5): {gebal:.1%}")
# puzzelrijen: percentiel van θ binnen hun eigen grootteklasse [m/2, 2m]
out.append("\npuzzelrijen: percentiel van θ binnen de klasse [m/2, 2m]")
for m, p, q in S:
    if m in PUZ:
        th = 0.5 * math.log(q / p)
        kl = [0.5 * math.log(qq / pp) for mm, pp, qq in S if m / 2 <= mm <= 2 * m]
        pct = sum(1 for t in kl if t <= th) / len(kl)
        out.append(f"  m = {m:4d} = {p}·{q}: θ = {th:.3f}, percentiel {pct:.0%} van {len(kl)} semipriemen in [{m//2}, {2*m}]")
out.append(f"rekentijd {time.time()-t0:.1f} s")
open('results/r18_10.txt', 'w').write("\n".join(out) + "\n"); print("\n".join(out))

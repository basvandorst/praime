"""Ronde 18, idee 2: Hardy–Littlewood voor kolommen (a) en rijen (b) van het veld.
Kolom a: G(a) = #{p<q oneven priem, p+q = 2a} (Goldbach-splitsingen in verschillende priemen).
HL-voorspelling (bekende heuristiek/vermoeden, Hardy–Littlewood 1923): geordende representaties van 2a ≈ 2C₂ ∏_{ℓ|a, ℓ>2} (ℓ−1)/(ℓ−2) · ∫dt/(ln t ln(2a−t));
ongeordend p<q is de helft: G̃(a) = C₂ ∏ (ℓ−1)/(ℓ−2) · ∫_3^{2a−3} dt/(ln t · ln(2a−t)). Geen constante gefit.
Rij b: R(b, X) = #{p < q ≤ X: q − p = 2b} (priemparen met verschil 2b, p ≥ 3), HL: R̃ = 2C₂ ∏_{ℓ|b, ℓ>2} (ℓ−1)/(ℓ−2) · X/ln²X.
Hier is het veld begrensd door q < 1000, dus kolommen zijn volledig voor a ≤ 500 en rijen voor X = 1000 (q ≤ 997)."""
import json, math, time, collections
t0 = time.time()
D = json.load(open('results/lijst_13861.json'))['rows']
C2 = 0.6601618158468696
def sing(n):  # ∏_{ℓ|n, ℓ oneven priem} (ℓ−1)/(ℓ−2)
    s = 1.0; d = 3; n = abs(n)
    while n % 2 == 0: n //= 2
    while d * d <= n:
        if n % d == 0:
            s *= (d - 1) / (d - 2)
            while n % d == 0: n //= d
        d += 2
    if n > 1: s *= (n - 1) / (n - 2)
    return s
# --- kolommen: G(a) uit het veld (volledig voor a ≤ 498: q = 2a − 3 ≤ 993 < 1000)
G = collections.Counter(r[0] for r in D)
# HL voor Goldbach: aantal representaties van 2a als p+q (geordend, p,q ≥ 3) ≈ 2 C₂ ∏_{ℓ | a} (ℓ−1)/(ℓ−2) · 2a / ln²(2a); ongeordend met p<q ≈ helft.
def Gt(a): return C2 * sing(a) * 2 * a / math.log(2 * a) ** 2
def Li2(a):  # scherpere variant: integraal ∫₂^{2a} dt / (ln t · ln(2a − t)) ≈ geeft dezelfde orde; we gebruiken de eenvoudige vorm
    n = 400; s = 0.0; lo, hi = 3.0, 2 * a - 3.0
    if hi <= lo: return 0.0
    h = (hi - lo) / n
    for i in range(n + 1):
        t = lo + i * h; w = 0.5 if i in (0, n) else 1.0
        s += w / (math.log(t) * math.log(2 * a - t))
    return s * h
def Gt2(a): return C2 * sing(a) * Li2(a)  # geordend 2C₂·S·∫, ongeordend p<q = helft = C₂·S·∫
A = [a for a in range(20, 499)]
rat1 = [G[a] / Gt(a) for a in A]; rat2 = [G[a] / Gt2(a) for a in A]
mean = lambda v: sum(v) / len(v); sd = lambda v: (sum((x - mean(v))**2 for x in v) / len(v)) ** 0.5
lines = ["Ronde 18, idee 2: Hardy–Littlewood (bekende heuristiek) getoetst op het veld, kolommen a = 20 … 498 (volledig want q ≤ 993)",
         f"G/G̃ met 2a/ln²(2a): gemiddeld {mean(rat1):.3f} ± {sd(rat1):.3f}; met integraal ∫dt/(ln t ln(2a−t)): gemiddeld {mean(rat2):.3f} ± {sd(rat2):.3f}"]
for naam, f in (("3 | a", lambda a: a % 3 == 0), ("3 ∤ a", lambda a: a % 3), ("5 | a", lambda a: a % 5 == 0), ("15 | a", lambda a: a % 15 == 0), ("ggd(a,30)=1", lambda a: a % 2 and a % 3 and a % 5)):
    sel = [G[a] / Gt2(a) for a in A if f(a)]
    lines.append(f"  kolommen {naam:12s}: gemeten/voorspeld = {mean(sel):.3f} ± {sd(sel):.3f}  (n = {len(sel)})")
# zonder singuliere factor: hoe groot is de fout dan?
rat0 = [G[a] / (C2 * Li2(a)) for a in A]
lines.append(f"zonder ∏(ℓ−1)/(ℓ−2): gemiddeld {mean(rat0):.3f} ± {sd(rat0):.3f}  → de restklasse-factor verklaart de spreiding ({sd(rat0):.3f} → {sd(rat2):.3f})")
# --- rijen: R(b) = aantal priemparen q − p = 2b met q ≤ 997, p ≥ 3
R = collections.Counter(r[1] for r in D)
X = 1000.0
def Rt(b):  # 2 C₂ ∏ (ℓ−1)/(ℓ−2) ∫_3^{X−2b} dt/(ln t ln(t+2b))
    n = 400; lo, hi = 3.0, X - 2 * b
    if hi <= lo: return 0.0
    h = (hi - lo) / n; s = 0.0
    for i in range(n + 1):
        t = lo + i * h; w = 0.5 if i in (0, n) else 1.0
        s += w / (math.log(t) * math.log(t + 2 * b))
    return 2 * C2 * sing(b) * s * h
B = [b for b in range(1, 300)]
ratb = [R[b] / Rt(b) for b in B]
lines.append(f"rijen b = 1 … 299 (q ≤ 997): R/R̃ gemiddeld {mean(ratb):.3f} ± {sd(ratb):.3f}")
for naam, f in (("3 | b", lambda b: b % 3 == 0), ("3 ∤ b", lambda b: b % 3), ("15 | b", lambda b: b % 15 == 0), ("105 | b", lambda b: b % 105 == 0)):
    sel = [R[b] / Rt(b) for b in B if f(b)]
    lines.append(f"  rijen {naam:8s}: gemeten/voorspeld = {mean(sel):.3f} ± {sd(sel):.3f}  (n = {len(sel)})")
ratb0 = [R[b] / (Rt(b) / sing(b)) for b in B]
lines.append(f"zonder ∏(ℓ−1)/(ℓ−2): {mean(ratb0):.3f} ± {sd(ratb0):.3f}")
# dichtste rijen en kolommen
top_r = sorted(B, key=lambda b: -R[b])[:6]; top_c = sorted(A, key=lambda a: -G[a])[:6]
lines.append("dichtste rijen b: " + ", ".join(f"{b} ({R[b]}, voorspeld {Rt(b):.1f})" for b in top_r))
lines.append("dichtste kolommen a: " + ", ".join(f"{a} ({G[a]}, voorspeld {Gt2(a):.1f})" for a in top_c))
# puzzelrijen: hun kolom en rij
for m, a, b in ((15, 4, 1), (21, 5, 2), (39, 8, 5), (65, 9, 4), (91, 10, 3), (115, 14, 9), (209, 15, 4)):
    lines.append(f"puzzel m={m}: kolom a={a} heeft {G[a]} stippen (HL {Gt2(a):.1f}), rij b={b} heeft {R[b]} stippen (HL {Rt(b):.1f})")
lines.append(f"rekentijd {time.time() - t0:.1f} s")
open('results/r18_02.txt', 'w').write("\n".join(lines) + "\n"); print("\n".join(lines))

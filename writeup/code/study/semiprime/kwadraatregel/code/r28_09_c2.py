"""Ronde 28, idee 9: c₂ (en c₃, c_k) in gesloten vorm.
c_k = lim_y [Σ_{p≤y} (ln p)^k/p − (ln y)^k/k].  Via Laplace in u = ln y: Σ_p (ln p)^k/p^{1+δ} = (k−1)!/δ^k + (−1)^{k−1}(k−1)!·a_{k−1} + o(1), waarbij
F(s) = Σ_p ln p/p^s = −ζ'/ζ(s) − G(s) = 1/ε + Σ_n a_n ε^n (ε = s−1), G(s) = Σ_p Σ_{j≥2} ln p/p^{js} (priemmachten).
Dus c_k = (−1)^{k−1}(k−1)!·a_{k−1}:  c₁ = a₀ = −γ − G(1) = E₁ (Mertens);  c₂ = −a₁ = −(γ² + 2γ₁) − Σ_p ln²p·Σ_{j≥2} j/p^j;
c₃ = 2a₂ = −(3γ₂ + 6γγ₁ + 2γ³) − Σ_p ln³p·Σ_{j≥2} j²/p^j   (γ_n Stieltjes-constanten; −ζ'/ζ = 1/ε − γ + (γ²+2γ₁)ε − (3γ₂/2 + 3γγ₁ + γ³)ε² + …).
Toets tegen c_k(y) uit echte priemen tot 10⁸ (bytearray-zeef) met de PNT-rest ~ ln y/√y als foutmaat, en Richardson-extrapolatie."""
import math, os, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
gamma = 0.5772156649015329; g1 = -0.0728158454836767; g2 = -0.0096903631928723; g3 = 0.0020538344203034; LN2 = math.log(2); M = 0.2614972128476428
# zeef tot 1e8
Y = 10**8; s = bytearray([1]) * (Y//2 + 1); s[0] = 0   # index i ↔ 2i+1
for i in range(1, (int(Y**0.5) >> 1) + 1):
    if s[i]:
        p = 2*i + 1; st = (p*p) >> 1; s[st::p] = bytearray(len(range(st, Y//2 + 1, p)))
P("# Ronde 28 idee 9: c_k in gesloten vorm via de Laurent-reeks van F(s) = Σ_p ln p/p^s = −ζ'/ζ − (priemmachten): c_k = (−1)^{k−1}(k−1)!·a_{k−1}")
P(f"# zeef tot {Y:.0e}: {time.time()-t0:.1f} s")
# priemmachtensommen (snel convergent, p tot 1e6 ruim genoeg)
G1 = G2 = G3 = 0.0
# p = 2 apart
def pm_sums(p):
    x = 1.0 / p; lp = math.log(p)
    s1 = x*x/(1-x)                      # Σ_{j≥2} x^j
    s2 = x*x*(2-x)/(1-x)**2             # Σ_{j≥2} j x^j
    s3 = (x*(1+x)/(1-x)**3) - x         # Σ_{j≥2} j² x^j
    return lp*s1, lp*lp*s2, lp**3*s3
a, b, c = pm_sums(2); G1 += a; G2 += b; G3 += c
for i in range(1, 500000):
    if s[i]:
        a, b, c = pm_sums(2*i+1); G1 += a; G2 += b; G3 += c
E1 = -gamma - G1
eta1 = gamma**2 + 2*g1; eta2 = -(1.5*g2 + 3*gamma*g1 + gamma**3)
c1_cl = E1; c2_cl = -(eta1 - (-G2)) ; c3_cl = 2*(eta2 - G3/2)
# let op tekens: G'(1) = −Σ ln²p Σ j/p^j = −G2 ; a1 = eta1 − G'(1) = eta1 + G2 ; c2 = −a1 = −eta1 − G2
c2_cl = -eta1 - G2
# G''(1) = +Σ ln³p Σ j²/p^j = G3 ; a2 = eta2 − G3/2 ; c3 = 2 a2 = 2 eta2 − G3
c3_cl = 2*eta2 - G3
P(f"\nconstanten: γ = {gamma:.10f}, γ₁ = {g1:.10f}, γ₂ = {g2:.10f}; Σ_p ln p/(p(p−1)) = {G1:.10f}; Σ_p ln²p Σ_{{j≥2}} j/p^j = {G2:.10f}; Σ_p ln³p Σ_{{j≥2}} j²/p^j = {G3:.10f}")
P(f"gesloten vorm: c₁ = E₁ = −γ − Σ ln p/(p(p−1)) = {c1_cl:.8f}")
P(f"               c₂ = −(γ² + 2γ₁) − Σ_p (2p−1) ln²p/(p(p−1)²) = {c2_cl:.8f}   [γ²+2γ₁ = {eta1:.8f}]")
P(f"               c₃ = −(3γ₂ + 6γγ₁ + 2γ³) − Σ_p ln³p·[p⁻¹(1+p⁻¹)/(1−p⁻¹)³ − p⁻¹] = {c3_cl:.6f}   [−(3γ₂+6γγ₁+2γ³) = {2*eta2:.8f}]")
# numeriek c_k(y)
targets = [10**5, 10**6, 10**7, 2*10**7, 5*10**7, 10**8]
acc = [0.0, 0.0, 0.0, 0.0]; idx = 1; ck = {}
P(f"\nnumeriek c_k(y) = Σ_{{p≤y}} ln^k p/p − ln^k y/k (incl. p = 2):")
P(f"  {'y':>6} {'c₁(y)':>11} {'c₁−cl':>9} {'c₂(y)':>11} {'c₂−cl':>9} {'c₃(y)':>11} {'c₃−cl':>9} {'ln y/√y':>9}")
acc1 = math.log(2)/2; acc2 = math.log(2)**2/2; acc3 = math.log(2)**3/2
pos = 1
for y in targets:
    hi = y // 2
    while pos <= hi:
        if s[pos]:
            p = 2*pos + 1; lp = math.log(p); t = lp / p; acc1 += t; t *= lp; acc2 += t; t *= lp; acc3 += t
        pos += 1
    ly = math.log(y); ck[y] = (acc1 - ly, acc2 - ly**2/2, acc3 - ly**3/3)
    P(f"  {y:>6.0e} {ck[y][0]:>11.6f} {ck[y][0]-c1_cl:>+9.5f} {ck[y][1]:>11.6f} {ck[y][1]-c2_cl:>+9.5f} {ck[y][2]:>11.5f} {ck[y][2]-c3_cl:>+9.4f} {ly/math.sqrt(y):>9.5f}")
# verhouding afwijking / (ln y/√y): PNT-rest θ(y) − y ≈ −√y·(…) geeft c_k(y) − c_k ≈ R(y)·ln^{k−1}y/y + staart
P("  afwijking gedeeld door ln^{k−1}y/√y (verwacht ongeveer constant als de rest de PNT-rest θ(y) − y ~ −√y·O(1) is):")
for y in targets[2:]:
    ly = math.log(y); sq = math.sqrt(y)
    P(f"    y = {y:.0e}: k=1 {(ck[y][0]-c1_cl)*sq:+.3f}  k=2 {(ck[y][1]-c2_cl)*sq/ly:+.3f}  k=3 {(ck[y][2]-c3_cl)*sq/ly**2:+.3f}")
# Richardson in ln y/√y tussen 1e7 en 1e8 (aanname: afwijking ∝ ln^{k−1}y/√y)
def rich(k):
    y1, y2 = 10**7, 10**8; e1 = math.log(y1)**(k-1)/math.sqrt(y1); e2 = math.log(y2)**(k-1)/math.sqrt(y2)
    v1, v2 = ck[y1][k-1], ck[y2][k-1]; return (v2*e1 - v1*e2) / (e1 - e2)
P(f"  Richardson (10⁷, 10⁸, rest ∝ ln^{{k−1}}y/√y): c₁ ≈ {rich(1):.6f} (cl {c1_cl:.6f}), c₂ ≈ {rich(2):.5f} (cl {c2_cl:.5f}), c₃ ≈ {rich(3):.4f} (cl {c3_cl:.4f})")
# D₁-staart en S(x) derde-orde-constante met gesloten c₂, c₃
D1inf = E1 - 0.5*LN2; d1b = c2_cl - LN2**2/4; d1c = c3_cl - LN2**3/8
P(f"\nD₁(x) = D₁∞ + (c₂ − ¼ln²2)/L + (c₃ − ⅛ln³2)/L² + …  met D₁∞ = {D1inf:.6f}, c₂ − ¼ln²2 = {d1b:.5f}, c₃ − ⅛ln³2 = {d1c:.4f}  (27.9: −2,551−0,120 = −2,671, −10,18−0,042 = −10,22 numeriek)")
for ex in (8, 10, 12, 14):
    L = ex*math.log(10); P(f"  x = 10^{ex}: D₁ ≈ {D1inf + d1b/L + d1c/L**2:.4f}   (27.9 direct: {dict(zip((8,10,12,14),(-1.8228,-1.8114,-1.7952,-1.7775)))[ex]:.4f})")
P(f"S(x)-constante tweede orde: M − 3/2 + E₁ − ½ln2 = {M - 1.5 + E1 - 0.5*LN2:.6f}; de volgende (x/L³)-term bevat c₂ − ¼ln²2 = {d1b:.4f} plus li-derde-orde- en Σπ(p)-termen (niet afgeleid).")
P("\nBekende theorie: Mertens (c₁), Stieltjes-constanten/Laurent-reeks van ζ'/ζ; de uitdrukkingen voor c₂ en c₃ volgen door termsgewijs differentiëren en de Laplace-koppeling")
P("c_k = (−1)^{k−1}(k−1)! a_{k−1} (geldig omdat de PNT-rest o(1) is). Nieuw is alleen het expliciete opschrijven en de numerieke controle op 4–5 cijfers.")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r28_09.txt', 'w').write('\n'.join(out) + '\n')

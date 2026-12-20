"""31: σ(n)/n tegen n: priemen 1+1/p, lijst (1+1/p)(1+1/q). Uit: alles; in: de staart (grote m, kleine waarden)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
def sigma_ratio_lijst(r): a, b, m, p, q = r; return (1 + 1 / p) * (1 + 1 / q)
def teken(v, r):
    # hulplijnen: y = 1 + 1/p + (1+1/p)/q voor vaste p -> krommen; y = 1 + 1/n grens priemen
    for p in (3, 5, 7, 11, 13):
        for q in range(p + 2, C.mN // p + 1, 2):
            m = p * q
            if v.binnen(m, (1 + 1 / p) * (1 + 1 / q)): v.stip(m, (1 + 1 / p) * (1 + 1 / q), 0.5, (225, 225, 220))
    for n in range(9, C.mN, 4): v.stip(n, 1 + (2 * n ** 0.5 + 1) / n, 0.5, (170, 170, 170))   # AM-GM-grens: p+q >= 2*sqrt(m)
    for p in C.PR: v.stip(p, 1 + 1 / p, r, C.ZWART)
    for rec in C.S: v.stip(rec[2], sigma_ratio_lijst(rec), r, C.kleur(rec[3]))
    for k in range(1, 6): v.lijn(v.x0, 1 + k * 0.1, v.x1, 1 + k * 0.1, C.RASTER) if v.binnen(v.x0, 1 + k * 0.1) else None
C.tweeluik('3131_sigma_ratio', teken, (0, C.mN, 0.99, 1.6), (12000, C.mN, 0.999, 1.03), H=600, r_uit=1.2, r_in=2.5)
# meting
import statistics as st
L = [sigma_ratio_lijst(r) for r in C.S]; Pv = [1 + 1 / p for p in C.PR]
gem_L = st.mean(L); gem_P = st.mean(Pv)
# per p-klasse: limiet (1+1/p)
print(f"gem σ(m)/m lijst = {gem_L:.5f}; gem σ(p)/p priemen = {gem_P:.6f}; min lijst = {min(L):.5f} (m={C.S[L.index(min(L))][2]})")
print("Dirichlet: gemiddelde σ(n)/n over alle n -> π²/6 =", round(3.141592653589793**2 / 6, 5))
alle = []
for n in range(2, C.mN + 1):
    s = 1; m = n
    while m > 1:
        p = C.spf[m]; e = 0
        while m % p == 0: m //= p; e += 1
        s *= (p ** (e + 1) - 1) // (p - 1)
    alle.append(s / n)
print(f"gem σ(n)/n over 2..m_N = {st.mean(alle):.5f}")
print("controle σ(m)/m = 1 + (2a+1)/m:", all(abs(sigma_ratio_lijst(r) - (1 + (2 * r[0] + 1) / r[2])) < 1e-12 for r in C.S))

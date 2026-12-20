"""32: φ(n)/n: priemen 1−1/p, lijst (1−1/p)(1−1/q); en de kaart (φ(m), σ(m)) met σ+φ = 2m+2, σ−φ = 4a."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
def sig_phi(n):
    s = 1; f = 1; m = n
    while m > 1:
        p = C.spf[m]; e = 0
        while m % p == 0: m //= p; e += 1
        s *= (p ** (e + 1) - 1) // (p - 1); f *= p ** (e - 1) * (p - 1)
    return s, f
SF = {n: sig_phi(n) for n in range(2, C.mN + 1)}
def teken(v, r):
    for n in range(9, C.mN + 1, 2):
        if n in C.PRS or n in C.SEMD: continue
        v.stip(n, SF[n][1] / n, 0.5, (205, 205, 200))               # overige oneven n, grijs
    for n in range(9, C.mN, 4): v.stip(n, (1 - n ** 0.5) ** 2 / n, 0.5, (170, 170, 170))  # (1-1/√m)²: bovengrens lijst
    for p in C.PR: v.stip(p, 1 - 1 / p, r, C.ZWART)
    for a, b, m, p, q in C.S: v.stip(m, (1 - 1 / p) * (1 - 1 / q), r, C.kleur(p))
C.tweeluik('3132_phi_ratio', teken, (0, C.mN, 0.3, 1.01), (12000, C.mN, 0.97, 1.001), H=600, r_uit=1.2, r_in=2.5)
# meting: de kaart (φ, σ): σ+φ = 2m+2 en σ−φ = 4a op de lijst; hoe uniek is σ(n)+φ(n) = 2n+2?
ok = all(SF[m][0] + SF[m][1] == 2 * m + 2 and SF[m][0] - SF[m][1] == 4 * a for a, b, m, p, q in C.S)
hits = [n for n in range(2, C.mN + 1) if SF[n][0] + SF[n][1] == 2 * n + 2]
even_semi = [n for n in hits if n % 2 == 0]; andere = [n for n in hits if n % 2 and n not in C.SEMD]
print("identiteiten op lijst:", ok)
print(f"σ(n)+φ(n)=2n+2 voor n ≤ m_N: {len(hits)} oplossingen = {len(C.S)} lijst + {len(even_semi)} even 2q + {len(andere)} overige {andere[:10]}")
print("σ(n)+φ(n)=2n: priemen", sum(1 for n in range(2, C.mN + 1) if SF[n][0] + SF[n][1] == 2 * n) == len(C.PR) + 1)
import statistics as st
print(f"gem φ(m)/m lijst = {st.mean((1-1/p)*(1-1/q) for a,b,m,p,q in C.S):.5f}; alle n: {st.mean(SF[n][1]/n for n in SF):.5f} (6/π² = {6/3.141592653589793**2:.5f})")

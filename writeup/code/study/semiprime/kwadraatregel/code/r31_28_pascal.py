"""31-28 Pascal mod 3 (Sierpiński via Lucas 1878): rijen 0..242, cel C(n,k) mod 3; lijstgetallen en priemen als rijmarkering."""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
R = 243
rij = [1]; mod3 = [[1]]
for n in range(1, R):
    rij = [1] + [(rij[i] + rij[i + 1]) % 3 for i in range(len(rij) - 1)] + [1]; mod3.append(rij)
K1 = (150, 170, 210); K2 = (40, 60, 110)
def teken(v, r):
    for n in range(R):
        rw = mod3[n]
        for k, c in enumerate(rw):
            if c: v.vak(k - n / 2, -n - 1, 1, 1, K1 if c == 1 else K2)
        # rijmarkering direct links van de rij: lijst in kleur(p), priem zwart
        if n in C.SEMD: v.vak(-n / 2 - 6, -n - 1, 5, 1, C.kleur(C.SEMD[n][3]))
        elif n in C.PRS or n == 2: v.vak(-n / 2 - 6, -n - 1, 5, 1, C.ZWART)
        if r > 3 and v.binnen(0, -n - .5):
            v.tekst(-n / 2 - 5.8, -n - 0.1, str(n), C.WIT if (n in C.SEMD or n in C.PRS or n == 2) else (120, 120, 120), 1)
            for k, c in enumerate(rw):
                if c and v.binnen(k - n / 2 + .5, -n - .5): v.tekst(k - n / 2 + .3, -n - .15, str(c), C.WIT, 1)
C.tweeluik('3128_pascal', teken, (-R / 2 - 7, R / 2 + 1, -R, 0), (-21, 15, -27, 0), r_uit=1, r_in=4)
# meting 1 (Lucas): aantal niet-nullen in rij n mod 3 = Π (d_i + 1) over de 3-tallige cijfers; gemiddeld aandeel voor priemrijen vs lijstrijen vs alle oneven rijen
def nz(n): return sum(1 for c in mod3[n] if c)
P = [n for n in range(3, R) if n in C.PRS]; L = [n for n in range(R) if n in C.SEMD]; O = [n for n in range(9, R, 2)]
f = lambda A: sum(nz(n) / (n + 1) for n in A) / len(A)
print(f'rijen ≤ 242: {len(P)} priemrijen, {len(L)} lijstrijen; gemiddeld aandeel niet-nul mod 3: priem {f(P):.3f}, lijst {f(L):.3f}, alle oneven ≥ 9 {f(O):.3f}')
# meting 2 (eigen controle): rijen waarvan alle binnen-entries ≡ 0 mod n zijn — precies de priemen
from math import comb
alle0 = [n for n in range(2, R) if all(comb(n, k) % n == 0 for k in range(1, n))]
print(f'rijen n ≤ 242 met C(n,k) ≡ 0 mod n voor alle 0<k<n: {len(alle0)}; gelijk aan priemverzameling: {set(alle0) == {n for n in range(2, R) if C.spf[n] == n}}')
# voor lijstrijen m = pq: aantal k met C(m,k) ≢ 0 mod m
import statistics
niet0 = [sum(1 for k in range(1, m) if comb(m, k) % m) for m in L]
print(f'lijstrijen: aantal binnen-entries ≢ 0 mod m — min {min(niet0)}, mediaan {statistics.median(niet0)}, max {max(niet0)}; eerste vijf (m, aantal): {[(m, c) for m, c in zip(L, niet0)][:5]}')

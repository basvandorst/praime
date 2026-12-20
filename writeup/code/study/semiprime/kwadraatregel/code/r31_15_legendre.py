"""Vorm 15: restklassenraster (a mod ℓ, b mod ℓ) voor ℓ = 7, 11, 13: welke klassen draagt het veld?
Omdat p = a−b en q = a+b priem zijn, zijn de diagonalen a ≡ ±b (mod ℓ) alleen bezet door p = ℓ; de rest is uniform (Dirichlet 1837)."""
import sys, math, time
sys.path.insert(0, 'code'); import r31_common as C
t0 = time.time()
ELL = [7, 11, 13]
tel = {}
for l in ELL:
    T = [[0] * l for _ in range(l)]
    for a, b, m, p, q in C.S: T[a % l][b % l] += 1
    tel[l] = T
    diag = sum(T[i][j] for i in range(l) for j in range(l) if (i - j) % l == 0 or (i + j) % l == 0)
    off = [T[i][j] for i in range(l) for j in range(l) if (i - j) % l != 0 and (i + j) % l != 0]
    n_pl = sum(1 for r in C.S if r[3] == l)
    mu = sum(off) / len(off); chi2 = sum((x - mu) ** 2 / mu for x in off)
    print(f"ℓ={l}: op de diagonalen a≡±b: {diag} punten (= aantal lijstgetallen met p={l}: {n_pl}); "
          f"buiten de diagonalen {len(off)} cellen, gemiddeld {mu:.1f}, min {min(off)}, max {max(off)}, χ²/df = {chi2/(len(off)-1):.2f}")
# verklaring van de ongelijkheid: per diagonaal d = a−b ≡ p (mod ℓ) is het gewicht = #lijstgetallen met p ≡ d; binnen een diagonaal is q mod ℓ uniform
for l in ELL:
    T = tel[l]; gew = []; chi = 0.0; df = 0
    for d in range(l):
        cel = [T[(d + j) % l][j] for j in range(l) if (d + 2 * j) % l != 0]      # a = b + d, q = a + b = 2b + d ≢ 0
        tot = sum(cel); gew.append(tot)
        if tot >= 5 * len(cel):
            mu = tot / len(cel); chi += sum((x - mu) ** 2 / mu for x in cel); df += len(cel) - 1
    print(f"ℓ={l}: gewicht per diagonaal a−b ≡ d: {gew}; binnen de diagonalen (q mod ℓ) χ²/df = {chi/df:.2f} over df={df}")
# ook: hangt de klasse (a,b) mod ℓ samen met het Legendre-symbool (m/ℓ)? m = a²−b² ≡ (a−b)(a+b)
for l in ELL:
    res = sum(1 for r in C.S if C.legendre(r[2], l) == 1); nres = sum(1 for r in C.S if C.legendre(r[2], l) == -1)
    print(f"ℓ={l}: (m/ℓ)=+1: {res}, −1: {nres}, 0: {len(C.S)-res-nres}")
OFF = {7: 0, 11: 8, 13: 20}
def grijs(x, mx):
    t = x / mx if mx else 0; g = int(245 - 200 * t); return (g, g, min(255, g + 15))
def teken(v, r):
    fijn = (v.x1 - v.x0) < 20
    for l in ELL:
        T = tel[l]; mx = max(max(rij) for rij in T); x0 = OFF[l]
        for i in range(l):
            for j in range(l):
                c = grijs(T[i][j], mx)
                if (i - j) % l == 0 or (i + j) % l == 0:
                    c = (255, 225, 200) if T[i][j] == 0 else (230, 140, 70)
                v.vak(x0 + i, j, 1, 1, c)
                if fijn and v.binnen(x0 + i + 0.5, j + 0.5):
                    v.tekst(x0 + i + 0.12, j + 0.62, T[i][j], C.ZWART if T[i][j] < 0.6 * mx else C.WIT, 3)
        for k in range(l + 1):
            v.lijn(x0 + k, 0, x0 + k, l, C.WIT); v.lijn(x0, k, x0 + l, k, C.WIT)
        if not fijn:
            v.tekst(x0, -1.6, l, C.ZWART, 3)
        else:
            for k in range(l): v.tekst(x0 + k + 0.4, -0.15, k, C.ZWART, 3); v.tekst(x0 - 0.6, k + 0.7, k, C.ZWART, 3)
v, v2 = C.tweeluik('3115_legendre', teken, (-1, 34, -2.5, 14), (19, 33.5, -0.8, 13.2), W=900, H=425, r_uit=1, r_in=1)
# "in" opnieuw in 900×900 (vierkant venster)
v2 = C.View(19, 33.5, -0.8, 13.7, W=900, H=900); teken(v2, 1); v2.save(C.OUT + '3115_legendre_in.png')
print(f"tijd {time.time()-t0:.1f}s")

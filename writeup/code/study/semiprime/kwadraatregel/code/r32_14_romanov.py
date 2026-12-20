"""32-14 Romanov-kaart: voor oneven n het aantal k ≥ 1 met n − 2^k priem; nul = de Polignac-getal (n niet p + 2^k).
Romanov 1934 (positieve dichtheid van p + 2^k), de Polignac 1849 (vermoeden, weerlegd: 127), Erdős 1950 (hele restklasse
n ≡ 7629217 mod 11184810 via cover {3,5,7,13,17,241}). Raster: kolom = (n mod 210)/2, rij = n div 210; nullen zwart."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time(); N = 1_000_000
Z = C.zeef(N)
def aantal(n):
    k = 1; t = 0
    while (1 << k) < n:
        if Z[n - (1 << k)]: t += 1
        k += 1
    return t
A = {n: aantal(n) for n in range(3, N, 2)}
nul = [n for n in A if A[n] == 0]
print(f'oneven n < {N}: {len(A)}; nullen {len(nul)} = {len(nul)/len(A):.4f} van de oneven (repo 10⁷: 421 862/5·10⁶ = 0,0844); priem {sum(1 for n in nul if Z[n])}, samengesteld {sum(1 for n in nul if not Z[n])}')
print('eerste nullen:', nul[:12], ' eerste samengestelde nul:', next(n for n in nul if not Z[n]), ' [repo: 127, 149, 251, 331, 337, 373, 509, 599, 701, …; 905]')
for m in (3, 5, 7):
    for r in range(m):
        s = [n for n in A if n % m == r]; print(f'  n ≡ {r} mod {m}: nullen {sum(1 for n in s if A[n]==0)/len(s):.4f}, gemiddeld aantal k {sum(A[n] for n in s)/len(s):.2f}')
# Erdős-klasse: n ≡ 7629217 (mod 11184810) heeft nooit n − 2^k priem (cover 3,5,7,13,17,241) — controle op de klasse onder N? 7629217 > N; test enkele termen apart
erd = [7629217 + 11184810 * j for j in range(4)]
Zb = C.zeef(erd[-1])
print('Erdős-klasse termen', erd, '→ aantal k:', [sum(1 for k in range(1, n.bit_length()) if Zb[n - (1 << k)]) for n in erd])
mx = max(A.values()); print('maximum aantal k:', mx, 'bij', [n for n in A if A[n] == mx][:3], ' gemiddeld', round(sum(A.values()) / len(A), 2))
# ---------- beeld ----------
def kl(t):
    if t == 0: return (0, 0, 0)
    f = min(1.0, t / 14)
    return (int(235 - f * 200), int(240 - f * 120), int(250 - f * 60))
def raster(img, X0, Y0, X1, Y1, r0, r1, labels=False):
    P = Paneel(img, X0, Y0, X1, Y1, 0, 105, r0, r1)
    for n in range(max(3, 210 * r0 + 1), min(N, 210 * r1), 2):
        c = (n % 210) // 2; r = n // 210; t = A[n]
        if labels: P.vak(c + 0.05, r + 0.03, 0.9, 0.94, kl(t)); P.tekst(c + 0.15, r + 0.5, str(t), C.ZWART if t else C.WIT, 1)
        else: P.vak(c, r, 1, 1, kl(t))
    P.rand(); return P
img = C.Img(900, 900); P = raster(img, 30, 10, 870, 890, 0, 440); P.yas(50)
for c in range(0, 105, 15): img.text(30 + int(c * 8), 892, str(2 * c + 1), C.ZWART, 1)
P.kader(0, 105, 0, 10); img.save(C.OUT + '3214_romanov_uit.png')
img = C.Img(900, 900); P = raster(img, 30, 10, 870, 890, 0, 10, labels=True)
for n in nul:
    if n < 2100: c = (n % 210) // 2; r = n // 210; P.tekst(c + 0.1, r + 0.9, str(n), (214, 39, 40), 1)
for c in range(0, 105, 5): img.text(30 + int(c * 8), 892, str(2 * c + 1), C.ZWART, 1)
img.save(C.OUT + '3214_romanov_in.png')
print('tijd', round(time.time() - t0, 1), 's')

"""36: kwadratische-restdichtheid: #kwadraten mod n / n voor alle oneven n ≤ 6000 (brute kracht);
lijst: coprieme QR = (p−1)(q−1)/4, alle kwadraten mod pq = (p+1)(q+1)/4 = σ(m)/4."""
import sys, os, time; sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
NMAX = C.mN
t = time.time()
def nsq(n):
    s = set(); 
    for x in range(n // 2 + 1): s.add(x * x % n)
    return len(s)
K = {n: nsq(n) for n in range(3, NMAX + 1, 2)}
print("brute kracht tot", NMAX, "in", round(time.time() - t, 1), "s")
def teken(v, r):
    for y in (0.5, 0.25, 0.125): v.lijn(v.x0, y, v.x1, y, C.RASTER)
    for n in range(9, NMAX + 1, 2):
        if n in C.PRS or n in C.SEMD: continue
        v.stip(n, K[n] / n, 0.5, (190, 190, 185))
    for p in C.PR:
        if p <= NMAX: v.stip(p, K[p] / p, r, C.ZWART)
    for a, b, m, p, q in C.S:
        if m <= NMAX: v.stip(m, K[m] / m, r, C.kleur(p))
C.tweeluik('3136_kwadraatresten', teken, (0, NMAX, 0, 0.6), (0, NMAX, 0.24, 0.36), H=700, r_uit=1.3, r_in=2.2)
# controles
okc = True; oks = True
for a, b, m, p, q in C.S:
    if m > NMAX: break
    # coprieme kwadraatresten: brute kracht
    s = set()
    for x in range(1, m):
        if x % p and x % q: s.add(x * x % m)
    okc &= len(s) == (p - 1) * (q - 1) // 4
    oks &= K[m] == (p + 1) * (q + 1) // 4
print("coprieme QR mod pq = (p−1)(q−1)/4:", okc, "; alle kwadraten mod pq = (p+1)(q+1)/4 = σ(m)/4:", oks)
print("priemen: #kwadraten mod p = (p+1)/2:", all(K[p] == (p + 1) // 2 for p in C.PR if p <= NMAX))
# gevolg: a = (4·#kwadraten(mod m) − m − 1)/2
print("a = (4·K(m) − m − 1)/2 op lijst ≤ NMAX:", all((4 * K[m] - m - 1) // 2 == a for a, b, m, p, q in C.S if m <= NMAX))
# hoe scherp scheidt K(n)/n de lijst van de rest? (n oneven samengesteld, niet lijst)
rest = [K[n] / n for n in range(9, NMAX + 1, 2) if n not in C.PRS and n not in C.SEMD]
lijst = [K[m] / m for a, b, m, p, q in C.S if m <= NMAX]
print(f"K/n lijst ∈ [{min(lijst):.4f}, {max(lijst):.4f}]; overige oneven samengestelde n: {sum(1 for x in rest if 0.25 < x < 0.5)} van {len(rest)} vallen in (1/4, 1/2) (p² en p³ e.d.)")

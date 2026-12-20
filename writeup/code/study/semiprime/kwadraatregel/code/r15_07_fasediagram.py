"""Idee 7: fasediagram van de methoden in r = q/p. Exacte stappentellingen versus de schaalvrije grenzen."""
import math, sys, time
sys.path.insert(0, '.')
from r14_common import priemen, rijen_pqfb
t0 = time.time()
P = [p for p in priemen(200) if p > 2]
paren = [(p, q) for i, p in enumerate(P) for q in P[i+1:]]
def kosten(p, q):
    m = p*q; f = (p+q)//2; b = (q-p)//2
    s = math.isqrt(m); s += 1  # m is geen kwadraat
    hyp_f = f - s + 1                 # f van ceil(sqrt m) tot f
    hyp_b = b + 1                     # b van 0 tot b
    proef = (p-1)//2                  # oneven kandidaten 3,5,...,p
    a = (p*p + q*q)//2; fermat_n = a - m   # a van sqrt(n)+1 = m+1 tot a (eerste geldige treffer met dubbele kwadraateis)
    return hyp_f, hyp_b, proef, fermat_n
from r14_common import zeef
Z = zeef(300)
def pi_(x): return sum(1 for i in range(2, x+1) if Z[i])
modellen = {"alle kandidaten 2..p (kosten p−1)": (lambda p: p-1, (1+math.sqrt(2))**2),
            "oneven kandidaten 3,5,..,p (kosten (p−1)/2)": (lambda p: (p-1)//2, 4.0),
            "alleen priemkandidaten (kosten π(p)−1)": (lambda p: pi_(p)-1, None)}
print("grens 'hyperbool-f wint van proefdeling' hangt af van wat één proefdeling kost; hyperbool-f kost d+1 met d = f − ⌈√m⌉ ≈ (√q−√p)²/2:")
for naam, (kost, rst) in modellen.items():
    wins = [(q/p) for p, q in paren if kosten(p, q)[0] < kost(p)]; loses = [(q/p) for p, q in paren if kosten(p, q)[0] > kost(p)]
    print(f"  {naam:46s}: theoretische grens r* = {rst if rst else 'schaalafhankelijk (≈ ln p · ...)'}; empirisch wint hyperbool tot r = {max(wins):.2f}, verliest vanaf r = {min(loses):.2f}")
fout = sum(1 for p, q in paren if (kosten(p, q)[0] < (p-1)) != ((math.sqrt(q)-math.sqrt(p))**2 < p - 1))
fout2 = sum(1 for p, q in paren if (kosten(p, q)[0] < (p-1)//2) != ((math.sqrt(q)-math.sqrt(p))**2 < (p-1)/2 - 0.5))
b_wint = sum(1 for p, q in paren if kosten(p, q)[1] < kosten(p, q)[0]); fermat_wint = sum(1 for p, q in paren if kosten(p, q)[3] < min(kosten(p, q)[:3]))
print(f"  {len(paren)} paren p<q<200: exacte regel '(√q−√p)² < p−1' (model 1) fout in {fout} gevallen (afronding); b-richting wint van f-richting in {b_wint}; Fermat-op-n wint ooit: {fermat_wint}")
print("  model 1 is gelijkwaardig met b² < √n, d.w.z. f² heeft in grondtal √n de twee cijfers '1, b²' (r < 3+2√2 = 5.83); model 2 geeft r < 4.")
for n, p, q, f, b in rijen_pqfb():
    hf, hb, pr, fn = kosten(p, q)
    print(f"  rij n={n:6d}: r={q/p:.2f}  stappen hyperbool-f {hf}, b-richting {hb}, proefdeling oneven {pr}, Fermat-op-n {fn}; b²={b*b} < √n={p*q}: {b*b < p*q}; f² in grondtal √n: {divmod(f*f, p*q)}")
# fasediagram-tabel in r
print("fasediagram met oneven proefdeling (model 2), winnaar per r-band, p<q<200:")
banden = [(1, 2), (2, 3), (3, 3.5), (3.5, 4), (4, 5), (5, 5.83), (5.83, 7), (7, 10), (10, 20), (20, 70)]
for lo, hi in banden:
    sel = [(p, q) for p, q in paren if lo <= q/p < hi]
    if not sel: continue
    k = [kosten(p, q) for p, q in sel]
    win = {"hyp-f": 0, "hyp-b": 0, "proef": 0, "fermat-n": 0}
    for hf, hb, pr, fn in k:
        w = min((hf, "hyp-f"), (hb, "hyp-b"), (pr, "proef"), (fn, "fermat-n"))[1]; win[w] += 1
    print(f"  r in [{lo:5.2f},{hi:5.2f}): {len(sel):3d} paren; winnaar: {win}")
print(f"tijd {time.time()-t0:.1f}s")

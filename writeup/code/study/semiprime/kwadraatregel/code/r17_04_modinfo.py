# Ronde 17, idee 4: modulaire informatie ⊥ grootte-informatie.
import sys, math, time, random
sys.path.insert(0, '.')
from r14_common import zeef
T0 = time.time(); random.seed(4)
out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
def H(ps):
    return -sum(p * math.log2(p) for p in ps if p > 0)

pr("=== Idee 4: modulaire informatie staat loodrecht op grootte-informatie (ronde 17) ===")
pr("Stelling (telling): voor oneven priem l en l niet | m is #{(f,b) mod l : f^2 - b^2 = m} = l - 1 (u = f-b loopt over (Z/l)*, v = m/u),")
pr("en #{b : f = x} = 1 + chi_l(x^2 - m). Dus P(f = x | m mod l) = (1 + chi(x^2 - m))/(l - 1) onder gelijkverdeling op de kegelsnede.")
pr("Gevolg: H(f mod l | m) = log2((l-1)/2) als m niet-rest, en 2/(l-1) log2(l-1) + (l-3)/(l-1) log2((l-1)/2) als m rest; marginaal P(f=0)=1/(l-1), P(f=x!=0)=(l-2)/(l-1)^2.")
pr("")
pr(f"{'l':>3} {'#opl':>5} {'H(f)':>7} {'H(f|m)':>7} {'I bits':>7} {'1-I':>8}")
theorie = {}
for l in [3,5,7,11,13,17,19,23,29,31,37,41,43,47]:
    chi = {x: 0 for x in range(l)}
    for x in range(1, l): chi[x * x % l] = 1
    for x in range(1, l):
        if chi[x] == 0: chi[x] = -1
    chi[0] = 0
    # exacte telling
    marg = [0.0] * l; Hc = 0.0; cnt_ok = True
    for m in range(1, l):
        w = [1 + chi[(x * x - m) % l] for x in range(l)]
        tot = sum(w); cnt_ok &= (tot == l - 1)
        ps = [wi / tot for wi in w]
        Hc += H(ps) / (l - 1)
        for x in range(l): marg[x] += ps[x] / (l - 1)
    Hm = H(marg); I = Hm - Hc
    theorie[l] = I
    pr(f"{l:>3} {'ok' if cnt_ok else 'NEE':>5} {Hm:7.4f} {Hc:7.4f} {I:7.4f} {1-I:8.4f}")
pr("Elke priem l levert dus I_l = 1 + log2(l/(l-1)) + O(log l / l) bit over f mod l: iets meer dan 1 bit (ongeveer de helft van de restklassen valt af), dalend naar 1.")
for S in ([3, 5, 7], [3, 5, 7, 11, 13]):
    L = math.prod(S); I = sum(theorie[l] for l in S)
    pr(f"CRT {S}: L = {L}, log2 L = {math.log2(L):.3f} bits, informatie over f mod L = {I:.3f} bits ({100*I/math.log2(L):.1f} % van log2 L)")
pr("")

# ---------- empirie ----------
LO, HI = 10 ** 6, 2 * 10 ** 6
primes = zeef(HI // 3 + 1)
plist = [p for p in range(3, HI // 3 + 1) if primes[p]]
# semipriemen p<q, p*q in [LO, HI]
rows = []
isp = primes
for p in plist:
    if p * p >= HI: break
    qlo = max(p + 2, (LO + p - 1) // p); qhi = HI // p
    if qlo % 2 == 0: qlo += 1
    for q in range(qlo, qhi + 1, 2):
        if isp[q] and q > p:
            rows.append((p, q))
N = len(rows)
pr(f"Empirie: {N} semipriemen pq met p<q oneven priem, m in [{LO}, {HI}] ({time.time()-T0:.1f} s)")
def mi(xs, ys):
    from collections import Counter
    cx = Counter(xs); cy = Counter(ys); cxy = Counter(zip(xs, ys)); n = len(xs)
    return sum(c / n * math.log2(c * n / (cx[x] * cy[y])) for (x, y), c in cxy.items())
def perm_noise(xs, ys, k=5):
    ys = list(ys); vals = []
    for _ in range(k):
        random.shuffle(ys); vals.append(mi(xs, ys))
    return sum(vals) / k, max(vals)
pr("")
pr("(a) I(f mod l ; m mod l) empirisch (plug-in) vs theorie; ruis = gemiddelde MI na permutatie van de m-residuen:")
fs = [(p + q) // 2 for p, q in rows]; ms = [p * q for p, q in rows]
ds_pre = []
for (p, q), f, m in zip(rows, fs, ms):
    s_ = math.isqrt(m); c_ = s_ if s_ * s_ == m else s_ + 1
    ds_pre.append(f - c_)
pr("   (kolom 'p>50': alleen rijen met p > 50; de kleine p domineren de steekproef (p = 3 alleen al is ~16 % van alle rijen) en maken f mod l deels")
pr("    een functie van m mod l: dat surplus is proefdelingsinformatie, geen kegelsnede-informatie)")
pr(f"{'l':>3} {'theorie':>8} {'empirie':>8} {'ruis':>8} {'p>50':>8} {'p>200':>8}")
for l in [3, 5, 7, 11, 13]:
    sel = [(f % l, m % l) for f, m in zip(fs, ms) if m % l]
    xs = [a for a, _ in sel]; ys = [b for _, b in sel]
    e = mi(xs, ys); nz, _ = perm_noise(xs, ys, 3)
    sel2 = [(f % l, m % l) for (p, q), f, m in zip(rows, fs, ms) if m % l and p > 50]
    e2 = mi([a for a, _ in sel2], [b for _, b in sel2])
    sel3 = [(f % l, m % l) for (p, q), f, m in zip(rows, fs, ms) if m % l and p > 200]
    e3 = mi([a for a, _ in sel3], [b for _, b in sel3])
    pr(f"{l:>3} {theorie[l]:8.4f} {e:8.4f} {nz:8.4f} {e2:8.4f} {e3:8.4f}")
pr(f"   aandeel rijen met p = 3: {100*sum(1 for p,q in rows if p==3)/N:.1f} %, p <= 50: {100*sum(1 for p,q in rows if p<=50)/N:.1f} %")
pr("   Controle modulair-type: I(f mod 2 ; m mod 4) = %.4f bit (Jacobi (-1|m), ronde 15); I(d = 0 ; m mod 4) = %.5f bit" % (
    mi([f % 2 for f in fs], [m % 4 for m in ms]), mi([int(d == 0) for d in ds_pre], [m % 4 for m in ms])))
pr("")
pr("(b) I(grootte-kenmerk ; m mod l) empirisch, met ruisniveau (gemiddelde en max van 5 permutaties):")
bs = [(q - p) // 2 for p, q in rows]
ds = []
for (p, q), f, m in zip(rows, fs, ms):
    s = math.isqrt(m); c = s if s * s == m else s + 1
    ds.append(f - c)
kenmerken = {
    "d = 0": [int(d == 0) for d in ds],
    "b < m^(1/4)": [int(b * b < math.isqrt(m)) for b, m in zip(bs, ms)],
    "round(log2 b)": [round(math.log2(b)) for b in bs],
    "r = q/p < 2": [int(q < 2 * p) for p, q in rows],
    "f mod 2 (controle, partieel)": [f % 2 for f in fs],
}
pr(f"{'kenmerk':30} {'l':>5} {'I(kenmerk;m mod l)':>19} {'ruis gem':>9} {'ruis max':>9}")
for naam, ks in kenmerken.items():
    for l in [3, 5, 7, 105]:
        sel = [(k, m % l) for k, m in zip(ks, ms) if math.gcd(m, l) == 1]
        xs = [a for a, _ in sel]; ys = [b for _, b in sel]
        e = mi(xs, ys); nz, nmax = perm_noise(xs, ys, 5)
        pr(f"{naam:30} {l:>5} {e:19.5f} {nz:9.5f} {nmax:9.5f}")
    if time.time() - T0 > 25: pr("(tijdslimiet)"); break
pr("")
pr("Lezing: over f mod l geeft elk residu bijna precies 1 bit (empirie = theorie binnen ruis), maar over de grootte van b, d of q/p geeft")
pr("m mod l niets boven het permutatieruisniveau; f mod 2 uit m mod 4 (Jacobi, ronde 15) is zelf weer modulaire informatie, geen grootte-informatie.")
pr("Residu-informatie is dus informatie over f mod L en orthogonaal aan de grootte-informatie (log2 d bits) die de hyperbool nodig heeft:")
pr("de QR-zeef maakt elke stap goedkoper (ronde 15/16), maar kan het aantal stappen d niet verkleinen; dit verklaart de ~0,01 bit van ronde 10.")
pr(f"Looptijd {time.time()-T0:.1f} s")
open('../results/r17_04.txt', 'w').write('\n'.join(out) + '\n')

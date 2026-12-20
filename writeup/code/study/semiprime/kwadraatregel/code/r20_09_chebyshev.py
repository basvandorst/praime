"""Ronde 20, idee 9: omgekeerde Chebyshev-bias. Draait code/r20_09_chebyshev (C) voor X = 3·10⁵, 10⁷, 10⁹, 5·10⁹; QR tegen niet-QR per modulus;
paartypes (p mod ℓ, q mod ℓ) (Dummit–Granville–Kisilevsky-bias); controle op 3·10⁵ in Python; het veld (a, b)."""
import subprocess, re, math, time, sys, json
t0 = time.time(); sys.path.insert(0, 'code')
from r19_common import semipriemen, veld
from r14_common import priemen
PR = [x for x in priemen(1000) if x > 2]
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
QR = {3: {1}, 4: {1}, 5: {1, 4}, 7: {1, 2, 4}, 8: {1}, 12: {1}}
def run(X):
    txt = subprocess.run(['./code/r20_09_chebyshev', str(X)], capture_output=True, text=True).stdout
    res = {'X': X}
    m = re.search(r'semipriemen p<q: (\d+); oneven priemen <= X: (\d+); tijd ([\d.]+)', txt)
    res['n'] = int(m[1]); res['np'] = int(m[2]); res['t'] = float(m[3])
    for blk in re.split(r'\nmod ', txt)[1:]:
        L = int(blk.split('\n')[0]); d = {'prime': {}, 'semi': {}, 'pair': {}}
        lines = blk.split('\n')
        for r, c in re.findall(r'(\d+): (\d+)', lines[1]): d['prime'][int(r)] = int(c)
        for r, c in re.findall(r'(\d+): (\d+)', lines[2]): d['semi'][int(r)] = int(c)
        for a, b, c in re.findall(r'\((\d+),(\d+)\): (\d+)', lines[3]): d['pair'][(int(a), int(b))] = int(c)
        res[L] = d
    return res
# controle 3·10⁵ met Python
S = semipriemen(300000)
R = run(300000)
ok = R['n'] == len(S)
c4 = {1: sum(1 for m, p, q in S if m % 4 == 1), 3: sum(1 for m, p, q in S if m % 4 == 3)}
P(f"Controle X = 3·10⁵: C telt {R['n']} semipriemen, Python {len(S)} ({'ok' if ok else 'FOUT'}); pq mod 4: C {R[4]['semi']}, Python {c4}")
P("\n1. Bias per modulus: QR-klassen tegen niet-QR-klassen onder de eenheden; Δ = (QR − nQR)/totaal, z = Δ·√totaal (toeval: |z| ≲ 2)")
P("   X        | ℓ  | priemen: QR  nQR  Δ_p     z_p   | semipriemen pq: QR  nQR  Δ_s     z_s   | QR-fractie als p, q onafhankelijk uit de priemverdeling")
P("   (Δ per klasse genormeerd: Δ = (QR/#QR − nQR/#nQR)/(totaal/φ(ℓ)); z = Δ·√totaal)")
RES = {}
for X in (300000, 10**7, 10**9, 5*10**9):
    R = RES[X] = run(X) if X != 300000 else R
    for L in (3, 4, 5, 7, 8, 12):
        d = R[L]; units = [r for r in range(1, L) if math.gcd(r, L) == 1]
        pq = sum(d['prime'].get(r, 0) for r in units if r in QR[L]); pn = sum(d['prime'].get(r, 0) for r in units if r not in QR[L])
        sq = sum(d['semi'].get(r, 0) for r in units if r in QR[L]); sn = sum(d['semi'].get(r, 0) for r in units if r not in QR[L])
        # bij 1 QR-klasse op φ eenheden: verwachte QR-fractie bij onafhankelijke p,q uit de priemverdeling
        fp = {r: d['prime'].get(r, 0) for r in units}; tp = sum(fp.values())
        exp_qr = sum(fp[a]*fp[b] for a in units for b in units if (a*b) % L in QR[L]) / tp**2
        nq = len(QR[L]) / len(units)
        kq = len(QR[L]); kn = len(units) - kq   # normeer per klasse: Δ = (QR/kq − nQR/kn) / (totaal/φ)
        Dp = (pq/kq - pn/kn) / ((pq + pn)/len(units)); Ds = (sq/kq - sn/kn) / ((sq + sn)/len(units))
        P(f"  {X:<10d}| {L:2d} | {pq/(pq+pn):.4f} {pn/(pq+pn):.4f} {Dp:+.5f} {Dp*math.sqrt(pq+pn):+6.1f} | {sq/(sq+sn):.4f} {sn/(sq+sn):.4f} {Ds:+.5f} {Ds*math.sqrt(sq+sn):+6.1f} | QR-fractie bij onafh. p,q uit priemverdeling {exp_qr:.5f} (uniform {nq:.4f})")
P("   Lezing: de priembias (Chebyshev, nQR > QR) is in de tellingen maar z_p ≈ −0,2 … −0,8 groot (de bias is ~√X/ln X op een telling ~X/ln X, dus z ~ 1/√ln X),")
P("   en de restklasse van pq zelf is binnen de ruis uniform (|z_s| < 0,4 op alle schalen): een 'omgekeerde' bias op pq mod ℓ is er niet (hij zou tweede orde zijn, Δ_s ≈ Δ_p²).")
# 2. DGK-paartypes mod 4 en mod 3
P("\n2. Paartypes (p mod ℓ, q mod ℓ) met p < q (Dummit–Granville–Kisilevsky 2016, 'big biases amongst products of two primes', bekende theorie): aandeel van elk type onder pq ≡ 1")
for L, qrcls in ((4, 1), (3, 1)):
    P(f"   mod {L}: X | (1,1) | (nQR,nQR) | (1,nQR) | (nQR,1) | aandeel (nQR,nQR) onder pq ≡ 1 | aandeel p ≡ nQR onder alle")
    for X in (300000, 10**7, 10**9, 5*10**9):
        d = RES[X][L]['pair']; n_ = 3 if L == 4 else 2
        a11 = d[(1, 1)]; ann = d[(n_, n_)]; a1n = d[(1, n_)]; an1 = d[(n_, 1)]
        P(f"     {X:<10d} {a11:>10d} {ann:>10d} {a1n:>10d} {an1:>10d}   {ann/(a11+ann):.4f}   {(ann+an1)/(a11+ann+a1n+an1):.4f}")
P("   De asymmetrie zit in p (de kleinste priem): p = 3, 7, 11, 19, 23 ≡ 3 (mod 4) dragen de meeste semipriemen (3·q alleen al 30 %), dus (3,·) ≫ (1,·); dat is een bias van orde 1/ln X, niet 1/√X.")
# 3. verhouding (nQR,nQR)/(1,1) als functie van X: DGK voorspellen dat het aandeel langzaam naar ½ kruipt
P("\n3. Het aandeel (3,3) onder pq ≡ 1 (mod 4) per X, tegen het model waarin het residu van p (kleinste priem) en dat van q onafhankelijk zijn met de gemeten marginalen:")
for X in (300000, 10**7, 10**9, 5*10**9):
    d = RES[X][4]
    a11 = d['pair'][(1, 1)]; a33 = d['pair'][(3, 3)]
    pr = d['pair']; P1 = pr[(1,1)]+pr[(1,3)]; P3 = pr[(3,1)]+pr[(3,3)]; Q1 = pr[(1,1)]+pr[(3,1)]; Q3 = pr[(1,3)]+pr[(3,3)]
    onafh = P3*Q3/(P1*Q1+P3*Q3)
    P(f"     X = {X:<10d}: gemeten {a33/(a11+a33):.4f}; afstand tot ½ = {a33/(a11+a33)-0.5:+.4f}; model p-residu ⊥ q-residu met de gemeten marginalen: {onafh:.4f}; p ≡ 3: {P3/(P1+P3):.4f}, q ≡ 3: {Q3/(Q1+Q3):.4f}")
# 4. het veld (a,b): m = (a−b)(a+b) mod ℓ
V = veld()
P(f"\n4. Veld (a, b), {len(V)} stippen (p, q < 1000): restklasse van m = a² − b² mod ℓ; de lijnen a ≡ ±b (mod ℓ) zijn m ≡ 0, dus alleen de rijen p = ℓ (en q = ℓ)")
for L in (3, 4, 5, 7, 8):
    cnt = {}
    for a, b, m, p, q, fl in V: cnt[m % L] = cnt.get(m % L, 0) + 1
    units = [r for r in range(1, L) if math.gcd(r, L) == 1]
    qr = sum(cnt.get(r, 0) for r in units if r in QR[L]); nq = sum(cnt.get(r, 0) for r in units if r not in QR[L])
    nul = sum(cnt.get(r, 0) for r in range(L) if math.gcd(r, L) > 1)
    P(f"   mod {L}: per klasse {dict(sorted(cnt.items()))}; QR {qr} tegen nQR {nq} (Δ = {(qr-nq)/(qr+nq):+.4f}, z = {(qr-nq)/math.sqrt(qr+nq):+.2f}); op de lijnen a ≡ ±b: {nul} = stippen met {L} | m")
pairs4 = {}
for a, b, m, p, q, fl in V: pairs4[(p % 4, q % 4)] = pairs4.get((p % 4, q % 4), 0) + 1
P(f"   paartypes mod 4 in het veld: {dict(sorted(pairs4.items()))} → aandeel (3,3) onder pq ≡ 1: {pairs4[(3,3)]/(pairs4[(3,3)]+pairs4[(1,1)]):.4f}; oneven priemen < 1000: ≡ 1 mod 4: {sum(1 for x in PR if x%4==1)}, ≡ 3: {sum(1 for x in PR if x%4==3)}")
P(f"   puzzelrijen m mod 4: " + ", ".join(f"{m}: {m%4} ({p%4},{q%4})" for m, p, q in [(15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)]))
P(f"\nrekentijd {time.time()-t0:.1f} s (C-zeven: " + ", ".join(f"{X}: {RES[X]['t']:.1f} s" for X in RES) + ")")
open('results/r20_09.txt', 'w').write('\n'.join(out) + '\n')

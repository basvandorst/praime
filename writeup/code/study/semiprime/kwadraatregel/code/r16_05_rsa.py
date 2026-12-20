# Ronde 16, idee 5: RSA-100 en RSA-achtige moduli in puzzelcoördinaten (f, b, r, d, hint-bits)
import sys, math, random, time
sys.path.insert(0, '.')
from r14_common import miller_rabin
t0 = time.time()
random.seed(16)

def coords(p, q):
    m = p * q
    f, b = (p + q) // 2, (q - p) // 2
    s = math.isqrt(m); ceil_s = s if s * s == m else s + 1
    d = f - ceil_s                      # hyperboolstappen (Fermat op sqrt(n))
    k_hint = max(0, math.ceil(math.log2(b * b / f / 1e9))) if b * b / f > 1e9 else 0  # W(k)=b^2/(f 2^k) < 1e9
    return dict(m=m, f=f, b=b, r=q / p, d=d, bbits=b.bit_length(), brel=b / math.sqrt(m),
                W0=b * b / f, khint=k_hint, rho=math.sqrt(p), trial=p)

def rnd_prime(bits):
    while True:
        c = random.getrandbits(bits) | (1 << (bits - 1)) | 1
        if miller_rabin(c, 12): return c

out = []
P = 37975227936943673922808872755445627854565536638199
Q = 40094690950920881030683735292761468389214899724061
N = 1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139
out.append("Idee 5: RSA-100 in puzzelcoordinaten")
out.append(f"p*q == RSA-100: {P*Q == N}; p priem: {miller_rabin(P,20)}; q priem: {miller_rabin(Q,20)}")
c = coords(P, Q)
out.append(f"m = pq heeft {len(str(c['m']))} cijfers, n = m^2 heeft {len(str(c['m']**2))} cijfers")
out.append(f"f = {c['f']}")
out.append(f"b = {c['b']}")
out.append(f"r = q/p = {c['r']:.6f}  (hyperboolfase: r < 4)")
out.append(f"d = f - ceil(sqrt m) = {c['d']}  ~ 10^{math.log10(c['d']):.2f} hyperboolstappen")
out.append(f"bits van b: {c['bbits']}; b/sqrt(m) = {c['brel']:.5f}")
out.append(f"W(0) = b^2/f = 10^{math.log10(c['W0']):.2f}; hint-bits voor < 1e9 stappen: k = {c['khint']} (van {c['bbits']} b-bits, dus {c['bbits']-c['khint']} bits mogen onbekend blijven)")
out.append(f"rho ~ sqrt(p) = 10^{math.log10(c['rho']):.2f}; proefdeling ~ p = 10^{math.log10(c['trial']):.2f}")
out.append(f"controle: f^2 - b^2 == m: {c['f']**2 - c['b']**2 == c['m']}")
out.append("")
for bits, cnt in ((256, 50), (512, 50)):
    rows = []
    for _ in range(cnt):
        p, q = sorted((rnd_prime(bits), rnd_prime(bits)))
        rows.append(coords(p, q))
    rs = sorted(x['r'] for x in rows); ds = sorted(math.log10(x['d']) for x in rows)
    ks = sorted(x['khint'] for x in rows); bb = sorted(x['brel'] for x in rows)
    out.append(f"{cnt} RSA-achtige moduli met p, q van {bits} bits (m {2*bits} bits):")
    out.append(f"  r = q/p: min {rs[0]:.4f}, mediaan {rs[cnt//2]:.4f}, max {rs[-1]:.4f}; alle < 4: {rs[-1] < 4}; alle < 2: {rs[-1] < 2}")
    out.append(f"  log10(hyperboolstappen d): min {ds[0]:.1f}, mediaan {ds[cnt//2]:.1f}, max {ds[-1]:.1f}")
    out.append(f"  b/sqrt(m): min {bb[0]:.4f}, mediaan {bb[cnt//2]:.4f}, max {bb[-1]:.4f}")
    out.append(f"  hint-bits k voor < 1e9 stappen: min {ks[0]}, mediaan {ks[cnt//2]}, max {ks[-1]} (b heeft ~{bits} bits)")
    out.append(f"  rho ~ 10^{bits*math.log10(2)/2:.1f}, proefdeling ~ 10^{bits*math.log10(2):.1f}")
    # kleinste d theoretisch: p,q beide bits-bit -> r in (1,2); d ~ b^2/(2 sqrt m) = (r-1)^2 sqrt(m) /(8 sqrt r) ...
    out.append("")
# theoretische relatie d ~ b^2/(2 sqrt m) controleren op RSA-100
out.append(f"RSA-100: b^2/(2 sqrt m) / d = {c['b']**2/(2*math.sqrt(c['m']))/c['d']:.6f} (verwacht ~1)")
out.append("Conclusie: elke RSA-rij ligt in de hyperboolfase (r < 2 < 4), maar d ~ (r-1)^2/(8 sqrt r) * sqrt(m) blijft exponentieel: fase zegt welke naieve methode wint, niet of iets haalbaar is.")
out.append(f"looptijd {time.time()-t0:.2f} s")
s = "\n".join(out); print(s); open('../results/r16_05.txt', 'w').write(s + "\n")

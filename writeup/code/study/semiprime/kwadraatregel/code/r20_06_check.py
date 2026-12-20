"""Ronde 20, idee 6: controle na afloop van een SIQS-run: leest N en factor uit het logbestand, controleert p·q = N, geeft f, b, d, r.
Gebruik: python3 code/r20_06_check.py [results/siqs_rsa100.txt] [--factor G]"""
import re, sys, math
sys.path.insert(0, 'code')
from r14_common import miller_rabin
pad = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'results/siqs_rsa100.txt'
g_arg = int(sys.argv[sys.argv.index('--factor') + 1]) if '--factor' in sys.argv else None
N = None; g = None; fin = None
for line in open(pad):
    m = re.match(r'N=(\d+) \((\d+) cijfers\)', line)
    if m: N = int(m[1])
    m = re.match(r'\s*klaar: ([\d.]+) s \(zeef ([\d.]+), lin\.alg\. ([\d.]+)\); relaties (\d+) uit (\d+) polynomen; factor (\d+)', line)
    if m: fin = (float(m[1]), float(m[2]), float(m[3]), int(m[4]), int(m[5])); g = int(m[6])
if g_arg is not None: g = g_arg
if N is None: print("geen N gevonden in", pad); sys.exit(1)
if g is None: print(f"run nog niet klaar (N heeft {len(str(N))} cijfers); laatste regel:", open(pad).read().strip().splitlines()[-1]); sys.exit(2)
if N % g: print(f"FOUT: {g} deelt N niet"); sys.exit(3)
p, q = sorted((g, N // g))
f = (p + q) // 2; b = (q - p) // 2; m = N
c = math.isqrt(m); c += (c * c < m)
d = f - c
print(f"N = {N} ({len(str(N))} cijfers)")
print(f"p = {p} ({len(str(p))} cijfers, priem: {miller_rabin(p)})")
print(f"q = {q} ({len(str(q))} cijfers, priem: {miller_rabin(q)})")
print(f"p·q = N: {p*q == N}; (p+q) even: {(p+q) % 2 == 0}")
print(f"f = (p+q)/2 = {f}")
print(f"b = (q−p)/2 = {b}")
print(f"f² − b² = N: {f*f - b*b == N}")
print(f"d = f − ⌈√N⌉ = {d} ≈ 10^{math.log10(d) if d > 0 else 0:.2f} (hyperboolstappen" + ("; ronde 16 voorspelde 10^46,2 voor RSA-100)" if len(str(N)) == 100 else ")"))
print(f"r = q/p = {q/p:.6f}, r − 1 = {q/p-1:.6f}, θ = ½ ln(q/p) = {0.5*math.log(q/p):.6f}")
if fin: print(f"run: totaal {fin[0]:.1f} s (zeef {fin[1]:.1f}, lin.alg. {fin[2]:.1f}), {fin[3]} relaties uit {fin[4]} polynomen")

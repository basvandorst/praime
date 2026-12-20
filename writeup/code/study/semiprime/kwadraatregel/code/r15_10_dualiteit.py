"""Idee 10: dualiteit plus/min. Gegeven a = f^2 + b^2 (priem): f, b via sqrt(-1) mod a en Euclides (Cornacchia) in polynomiale tijd."""
import math, sys, time, random
sys.path.insert(0, '.')
from r14_common import rijen_pqfb, miller_rabin
random.seed(1)
def sqrt_min1(a):
    """a priem ≡ 1 mod 4: r met r² ≡ −1 mod a."""
    while True:
        c = random.randrange(2, a-1)
        if pow(c, (a-1)//2, a) == a-1:
            return pow(c, (a-1)//4, a)
def cornacchia(a):
    r = sqrt_min1(a)
    if r > a//2: r = a - r
    x, y = a, r
    lim = math.isqrt(a)
    while y > lim: x, y = y, x % y
    f = y; b2 = a - f*f; b = math.isqrt(b2)
    assert b*b == b2
    return max(f, b), min(f, b)
t0 = time.time()
print("de zeven rijen, uit a = f²+b² terug naar f (en naar n):")
for n, p, q, f, b in rijen_pqfb():
    a = f*f + b*b; F, B = cornacchia(a)
    print(f"  a={a:4d} -> (f,b)=({F},{B}) -> n=(f²−b²)²={ (F*F-B*B)**2 }  {'OK' if (F, B) == (f, b) else 'FOUT'}")
def randprime(bits):
    while True:
        x = random.getrandbits(bits) | 1 | (1 << (bits-1))
        if miller_rabin(x, 16): return x
for cijfers in (30, 60, 100):
    bits = int(cijfers*3.33)
    while True:
        p = randprime(bits); q = randprime(bits)
        if p == q: continue
        if p > q: p, q = q, p
        f, b = (p+q)//2, (q-p)//2; a = f*f + b*b
        if miller_rabin(a, 16): break
    t1 = time.time(); F, B = cornacchia(a); t2 = time.time()
    print(f"  p,q van {cijfers} cijfers: a = f²+b² heeft {len(str(a))} cijfers en is priem; Cornacchia geeft (f,b) in {1000*(t2-t1):.1f} ms: {'OK' if (F,B)==(f,b) else 'FOUT'}; "
          f"de n-puzzel voor n=(f²−b²)² ({len(str((f*f-b*b)**2))} cijfers) zou ~{(b*b)/f:.1e} hyperboolstappen kosten")
print("  conclusie: f² + b² = a (definiete vorm) is bij priem a in polynomiale tijd op te lossen, f² − b² = √n (indefiniete vorm) is ontbinden; één teken scheidt triviaal van hard.")
print("  (als a samengesteld is, moet a eerst ontbonden worden en zijn er meerdere (f,b): dan is de duale puzzel zo hard als het ontbinden van a.)")
print(f"tijd {time.time()-t0:.2f}s")

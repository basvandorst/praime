"""Idee 10: één gesloten formule in n alleen.
f = 1/2 * ( sum_{k=1}^{sqrt n} k*floor(cos^2(pi n/k^2)) - sqrt n - 1 ).
Exacte versie (k^2 | n), zwevende-komma-versie, en Wilson-variant (alleen priem-k)."""
import math, time, sys
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import RIJEN, controle

def f_exact(n):
    m = math.isqrt(n)
    return (sum(k for k in range(1, m+1) if n % (k*k) == 0) - m - 1) // 2

def f_float(n):
    m = math.isqrt(n)
    S = sum(k * math.floor(math.cos(math.pi * n / (k*k))**2) for k in range(1, m+1))
    return (S - m - 1) / 2

def marge(n):
    """kleinste 1 - cos^2 over niet-delers: hoe veilig is de floor in zwevende komma."""
    m = math.isqrt(n)
    return min(1 - math.cos(math.pi * n / (k*k))**2 for k in range(1, m+1) if n % (k*k) != 0)

def f_wilson(n):
    """Variant met Wilson: k priem <=> (k-1)!+1 = 0 mod k. f = 1/2 * sum_{k<=sqrt n} k*[k priem]*[k | sqrt n]."""
    m = math.isqrt(n); S = 0; fact = 1  # fact = (k-1)! mod k wordt per k opnieuw gedaan (exact, klein)
    for k in range(2, m+1):
        if m % k == 0 and (math.factorial(k-1) + 1) % k == 0: S += k
    return S // 2

t0 = time.time()
out = []
ok = 0; tot = 0
for n, f in RIJEN:
    fe, ff, fw, mg = f_exact(n), f_float(n), f_wilson(n), marge(n)
    tot += 1; ok += (fe == f and ff == f and fw == f)
    out.append(f"n={n:6d} f={f:2d} exact={fe} float={ff} wilson={fw} veiligheidsmarge floor={mg:.2e}")
for n, p, q, f, b in controle(50):
    tot += 1; ok += (f_exact(n) == f and f_float(n) == f)
out.append(f"treffers: {ok}/{tot} (7 rijen: exact, float en Wilson; 91 controlegetallen: exact en float)")
out.append(f"aantal termen in de som voor n=43681: {math.isqrt(43681)} (= sqrt n), voor een 30-cijferig n: ~10^15")
out.append(f"tijd {time.time()-t0:.2f}s")
print("\n".join(out))

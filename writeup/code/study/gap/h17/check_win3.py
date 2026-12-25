"""Independent check of loop 293-295 (plain integers + sympy, no hull code).
1. Dirichlet identity 3^omega = d_3 * g with g(s^2 t^3) = (-3)^omega(s) 2^omega(t), (s, t) squarefree coprime, g = 0 elsewhere:
   checked for all n <= N1.
2. 3^omega(n) mod 9 = [omega = 0] + 3 [omega = 1], hence sum_W 3^omega == 3 PP(W) (mod 9) for 1 not in W: checked n <= N1.
3. T3 window count of win3.py against a direct d_3 sum, random windows below 10^6.
4. win3.window_pp_mod3 against a sympy prime-power count, random windows at 10^7 and 10^8."""
import sys, random
from sympy import factorint, isprime, perfect_power
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH17')
import win3

def g(m):
    v = 1
    for e in factorint(m).values():
        if e == 2: v *= -3
        elif e == 3: v *= 2
        else: return 0
    return v

def d3(n):
    v = 1
    for e in factorint(n).values(): v *= (e + 1) * (e + 2) // 2
    return v

N1 = 3000
bad = 0
for n in range(1, N1 + 1):
    om = len(factorint(n))
    conv = sum(g(m) * d3(n // m) for m in range(1, n + 1) if n % m == 0)
    if conv != 3 ** om: bad += 1
    if (3 ** om) % 9 != (1 if om == 0 else 3 if om == 1 else 0): bad += 1
print("identity 1-2 for n <=", N1, ": failures", bad)

random.seed(2); bad = 0
for i in range(100):
    P = random.randrange(1, 10 ** 6); Q = P + random.randrange(1, 200)
    if win3.T3_window(P, Q) != sum(d3(n) for n in range(P + 1, Q + 1)): bad += 1
print("T3 window vs direct d_3 sum, 100 windows below 1e6: failures", bad)

def pp(p, h):
    c = 0
    for n in range(p + 1, p + h + 1):
        if isprime(n): c += 1
        else:
            q = perfect_power(n)
            if q and isprime(q[0]): c += 1
    return c

bad = 0; tot = 0
for x0, hs, n in ((10 ** 7, (3, 5, 50), 20), (10 ** 8, (5, 300), 10)):
    for h in hs:
        for i in range(n):
            p = x0 + random.randrange(10 ** 6); tot += 1
            if win3.window_pp_mod3(p, h) != pp(p, h) % 3: bad += 1; print("MISMATCH", p, h)
print("window PP mod 3 vs sympy,", tot, "windows at 1e7-1e8: failures", bad)

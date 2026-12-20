"""Idee 9: informatie-werk-kromme. Bovenste k bits van b bekend -> hyperboolzoektocht in f-richting kost
W(k) ~ (b_hi^2 - b_lo^2)/(2f) ~ b^2/(f 2^k) stappen. Meting in de vier regimes van benchmark30."""
import math, sys, time, random
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import miller_rabin, is_sq

random.seed(11)
def nextprime(x):
    x |= 1
    while not miller_rabin(x): x += 2
    return x
regimes = {
    "A (p,q~10^7.5, b~10^5)": (nextprime(int(10**7.5) - 10**5), nextprime(int(10**7.5) + 10**5)),
    "D (p~10^7, q~10^8)":    (nextprime(10**7), nextprime(10**8)),
    "B (p~10^6, q~10^9)":    (nextprime(10**6), nextprime(10**9)),
    "C (p~10^3, q~10^12)":   (nextprime(10**3), nextprime(10**12)),
}
LIMIET = 2_000_000   # stappen die we echt uitvoeren
def zoek(m, b_lo, b_hi, f_echt):
    f = math.isqrt(m + b_lo*b_lo); 
    if f*f < m + b_lo*b_lo: f += 1
    steps = 0
    while True:
        steps += 1
        if is_sq(f*f - m): return f, steps
        f += 1
# kalibratie van de snelheid: 200000 stappen van de zoeklus op een getal van 30 cijfers
_m = regimes["C (p~10^3, q~10^12)"][0]*regimes["C (p~10^3, q~10^12)"][1]; _f0 = math.isqrt(_m)+1; _t = time.time()
for _i in range(200000): is_sq((_f0+_i)*(_f0+_i) - _m)
snelheid = 200000/(time.time()-_t)
print(f"kalibratie: {snelheid:.0f} zoekstappen per seconde")
print("regime | k bits van b | voorspeld W(k)=(b_hi²−b_lo²)/(2f) | gemeten stappen | tijd | k30 (bits nodig voor 30 s)")
for naam, (p, q) in regimes.items():
    m = p*q; f = (p+q)//2; b = (q-p)//2; nb = b.bit_length()
    k30 = None
    for k in range(0, nb+1):
        shift = nb - k
        b_lo = (b >> shift) << shift; b_hi = b_lo + (1 << shift) - 1
        voorsp = (b_hi*b_hi - b_lo*b_lo)/(2*f) + 1
        gemeten = tijd = None
        if voorsp <= LIMIET:
            t1 = time.time(); fg, gemeten = zoek(m, b_lo, b_hi, f); tijd = time.time()-t1
            assert fg == f
        if snelheid and k30 is None and voorsp/snelheid <= 30: k30 = k
        if k in (0, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40) or (gemeten is not None and k % 4 == 0):
            print(f"  {naam:24s} k={k:2d}: voorspeld {voorsp:12.3e}, gemeten {gemeten if gemeten is not None else '-':>10}, tijd {f'{tijd:.3f}s' if tijd is not None else '-':>8}")
    print(f"  -> {naam}: b heeft {nb} bits; met snelheid ~{snelheid:.0f} stappen/s zijn {k30} bits van b nodig voor 30 s; zonder bits: {((b*b)/(f))/snelheid:.2e} s")
print("Formule: W(k) ≈ b²/(f·2^k): elke bit halveert het werk (rechte lijn in log-schaal); entropie van f gegeven n is 0, alles is werk.")

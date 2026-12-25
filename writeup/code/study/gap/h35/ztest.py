from sympy import isprime, perfect_power
seq = []
for r in range(2, 61):
    p = 2**r; c = 0
    for t in range(1, 101):
        n = p + t
        if isprime(n) or (perfect_power(n) and isprime(perfect_power(n)[0])): c += 1
    seq.append(c)
print(seq)
from lib29 import bm_profile
print('BM profile of PP(2^r, 2^r+100], r=2..60:', bm_profile(seq))

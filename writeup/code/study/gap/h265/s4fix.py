# Correct characterisation of S4: d(k^2) = 1 mod 4  <=>  #{primes with ODD exponent in k} even
import json
from math import isqrt
N = 2*10**6
spf = list(range(N+1))
for p in range(2, isqrt(N)+1):
    if spf[p] == p:
        for q in range(p*p, N+1, p):
            if spf[q] == q: spf[q] = p
def facts(n):
    e = []
    while n > 1:
        p = spf[n]; c = 0
        while n % p == 0: n //= p; c += 1
        e.append(c)
    return e
res = {}
bad_odd = bad_ker = 0; tot = 0; cnt = 0
K = isqrt(N)
for k in range(1, K+1):
    ex = facts(k)
    dk2 = 1
    for c in ex: dk2 *= (2*c+1)
    cond_true = (dk2 % 4 == 1)
    odd_even = (sum(1 for c in ex if c % 2) % 2 == 0)      # corrected form
    ker_even = (len(ex) % 2 == 0)                          # the form I wrote (wrong)
    tot += 1
    if cond_true != odd_even: bad_odd += 1
    if cond_true != ker_even: bad_ker += 1
    if cond_true: cnt += 1
res['tested_k'] = tot
res['corrected_form_failures'] = bad_odd
res['form_I_wrote_failures'] = bad_ker
res['density_of_S4_among_squares'] = round(cnt/tot, 4)
# size of S4(Y) ~ c sqrt(Y): count for several Y
for Y in [10**4, 10**6, 4*10**6, N]:
    s = isqrt(Y); c = 0
    for k in range(1, s+1):
        ex = facts(k); dk2 = 1
        for e_ in ex: dk2 *= (2*e_+1)
        if dk2 % 4 == 1: c += 1
    res[f'S4({Y})'] = c; res[f'S4({Y})/sqrt(Y)'] = round(c/s, 4)
print(json.dumps(res, indent=1))
json.dump(res, open('s4fix.json','w'), indent=1)

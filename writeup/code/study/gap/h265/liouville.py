# d(k^2) = lambda(k) mod 4, and S4(Y) = (s + L(s))/2 with s = floor(sqrt Y), L = sum of Liouville.
import json
from math import isqrt
N = 3*10**6
spf = list(range(N+1))
for p in range(2, isqrt(N)+1):
    if spf[p] == p:
        for q in range(p*p, N+1, p):
            if spf[q] == q: spf[q] = p
K = isqrt(N)
lam = [0]*(K+1); lam[1] = 1
Om = [0]*(K+1)
for k in range(2, K+1):
    Om[k] = Om[k//spf[k]] + 1
    lam[k] = 1 if Om[k] % 2 == 0 else -1
bad = 0
for k in range(1, K+1):
    n = k; dk2 = 1
    while n > 1:
        p = spf[n]; c = 0
        while n % p == 0: n //= p; c += 1
        dk2 *= (2*c+1)
    want = 1 if lam[k] == 1 else 3
    if dk2 % 4 != want: bad += 1
res = {'d(k^2)=lambda(k) mod 4 failures': bad, 'tested': K}
L = [0]*(K+1)
for k in range(1, K+1): L[k] = L[k-1] + lam[k]
chk = 0
for Y in range(1, N+1, 1):
    pass
fails = 0; tested = 0
for Y in [10**4, 10**5, 10**6, 2*10**6, 2999999]:
    s = isqrt(Y)
    # S4(Y) counted directly
    c = 0
    for k in range(1, s+1):
        n = k; dk2 = 1
        while n > 1:
            p = spf[n]; cc = 0
            while n % p == 0: n //= p; cc += 1
            dk2 *= (2*cc+1)
        if dk2 % 4 == 1: c += 1
    tested += 1
    if c != (s + L[s])//2: fails += 1
    res[f'S4({Y})'] = c; res[f'(s+L(s))/2 at {Y}'] = (s + L[s])//2; res[f'L({s})'] = L[s]
res['S4_formula_failures'] = fails; res['S4_formula_tested'] = tested
print(json.dumps(res, indent=1))
json.dump(res, open('liouville.json','w'), indent=1)

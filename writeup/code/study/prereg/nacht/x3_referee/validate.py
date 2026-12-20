import sys, itertools
from fq import *
for r in (1, 2, 3):
    K = Field(r)
    q = K.q
    maxn = {1: 9, 2: 5, 3: 4}[r]
    for n in range(1, maxn + 1):
        s = 0
        ni = 0
        for code in range(q ** n):
            f = []
            c = code
            for _ in range(n):
                f.append(c % q); c //= q
            f.append(1)
            s += lam(K, f)
            if omega(K, f) == 1:
                ni += 1
        exp = q ** (n // 2) if n % 2 == 0 else -q ** ((n + 1) // 2)
        mob = {1: q, 2: (q*q-q)//2, 3: (q**3-q)//3, 4: (q**4-q*q)//4, 5: (q**5-q)//5, 6: (q**6-q**3-q**2+q)//6, 7:(q**7-q)//7, 8:(q**8-q**4)//8, 9:(q**9-q**3)//9}[n]
        print(q, n, s, exp, ni, mob, s == exp and ni == mob)

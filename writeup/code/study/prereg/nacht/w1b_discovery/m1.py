from lib import *
from collections import Counter
for n in range(8, 22):
    W = load('W', n); A = load('A', n); m = n - 2
    I = W[0]
    out = [n, I]
    for q in (4, 8, 16):
        out.append(dict(sorted(Counter(w % q for w in W[1:]).items())))
    out.append(dict(sorted(Counter((a // 2) % 4 for a in A[1:]).items())))
    out.append(dict(sorted(Counter(a % 3 for a in A[1:]).items())))
    print(*out)

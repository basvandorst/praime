import gmpy2
from gmpy2 import mpz, is_prime
a0=mpz(224584605939537911); d=mpz(81292139)*mpz(223092870)
ap=[a0+d*i for i in range(27)]
print("AP27 all prime:", all(is_prime(x) for x in ap))
print("a27 prime?", is_prime(a0+27*d))
import math
M=mpz(math.factorial(26))*d**26
a27=a0+27*d
for c in range(1,100000):
    f=a27+c*M
    if is_prime(f):
        print("c =",c,"f(27) digits:",len(str(f)),"prime")
        break
r=[a0+d*i for i in range(26)]
def P(x):
    pr=mpz(1)
    for ri in r: pr*=x-ri
    return x+d+c*pr
seq=[a0]
for i in range(27):
    seq.append(P(seq[-1]))
print("f(0..27) prime:", all(is_prime(x) for x in seq), "distinct:", len(set(seq))==28, "count:", len(seq))
print("f(27) ==", seq[27]==f)
print("f(27) =", str(f)[:40], "...", str(f)[-20:])

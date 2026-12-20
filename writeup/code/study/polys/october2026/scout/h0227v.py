import sys, gmpy2
from gmpy2 import mpz
n, a, E = map(int, open(sys.argv[1]).read().split())
a = mpz(a); b = mpz(2)**E
ok = 0; num = mpz(1); den = mpz(1)
for j in range(1, n + 2):
    num *= a; den *= b
    f = num // den
    pr = gmpy2.is_strong_bpsw_prp(f) and gmpy2.is_prime(f, 10)
    if not pr: break
    ok = j
print("consecutive prime floors j=1..", ok, "floor(t^%d) digits" % ok, len(str((a**ok)//(b**ok))), "next composite:", not pr)
print("t = a/2^E, E =", E, "a digits", len(str(a)))

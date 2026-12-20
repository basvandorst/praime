import gmpy2
N=gmpy2.mpz(10)**390636+999*gmpy2.mpz(10)**195317+1
s=gmpy2.digits(N); S=9*gmpy2.mpz(10)**195316; t=gmpy2.digits(S)
print(len(s), t in s, gmpy2.is_square(S), len(t), s==s[::-1], gmpy2.isqrt(S)==3*gmpy2.mpz(10)**97658)
print(gmpy2.is_prp(N,3) if False else "prp skipped")

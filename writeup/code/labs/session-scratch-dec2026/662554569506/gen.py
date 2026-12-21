import random, sys
def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, s = n-1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True
def rp(d):
    while True:
        n = random.randrange(10**(d-1), 10**d) | 1
        if is_prime(n): return n
random.seed(int(sys.argv[2]))
d = int(sys.argv[1]); a, b = d//2, d - d//2
p, q = rp(a), rp(b)
print(p*q, p, q)

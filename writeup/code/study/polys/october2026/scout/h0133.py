import gmpy2, sys
LIM=int(sys.argv[1])
Ks=[6,14,20,25,26,27,29,31,34,35,36,42,43,50]
def pp(n):
    if n<4: return None
    if not gmpy2.is_power(n): return None
    for e in range(int(gmpy2.bit_length(n)),1,-1):
        r,ex=gmpy2.iroot(n,e)
        if ex: 
            if gmpy2.is_prime(r): return (int(r),e)
            # r may itself be power of prime
            if gmpy2.is_power(r):
                for f in range(2,64):
                    s,ex2=gmpy2.iroot(r,f)
                    if ex2 and gmpy2.is_prime(s): return (int(s),e*f)
            return None
    return None
sols={}
p=gmpy2.mpz(2)
while p<LIM:
    w=p**3; e=3
    while True:
        for K in Ks:
            for other,sign in ((w+K,1),(w-K,-1)):
                r=pp(other)
                if r:
                    eq=f"{r[0]}^{r[1]} - {p}^{e}" if sign==1 else f"{p}^{e} - {r[0]}^{r[1]}"
                    sols.setdefault(K,set()).add(eq)
        w*=p; e+=1
        if w>LIM**3: break
    p=gmpy2.next_prime(p)
for K in Ks:
    for a in range(2,K+2):
        for b in range(a,K+2):
            if gmpy2.is_prime(a) and gmpy2.is_prime(b) and b*b-a*a==K: sols.setdefault(K,set()).add(f"{b}^2 - {a}^2")
print(sols)

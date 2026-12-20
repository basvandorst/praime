from sympy import isprime, nextprime, primerange
seq=[3,5]; used={3,5}; sums=set()
for i in range(4000):
    p=3
    while True:
        s=seq[-2]+seq[-1]+p
        if p not in used and s not in used and s!=p and isprime(s) and isprime(p): break
        p=nextprime(p)
    seq.append(p); used.add(p); used.add(s); sums.add(s)
    if i in (500,1000,2000,3999):
        miss=[q for q in primerange(3,max(seq)) if q not in used]
        print(i, "max term",max(seq),"first uncovered",miss[:8], "count uncovered < 10^4:", sum(1 for q in miss if q<10000))

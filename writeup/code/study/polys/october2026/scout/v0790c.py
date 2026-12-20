import gmpy2
E=1011111213514168410515114912813361473169261527
print('E prime',gmpy2.is_prime(E),'rev prime',gmpy2.is_prime(int(str(E)[::-1])),'palindrome',str(E)==str(E)[::-1])
em=[]; pr=0
for line in open('/tmp/prime/scout/v0790_below.txt'):
    s=line.strip(); v=int(s)
    if gmpy2.is_prime(v):
        pr+=1
        r=int(s[::-1])
        if r!=v and gmpy2.is_prime(r): em.append(v)
print('primes below',pr,'emirps below',sorted(em)[:3])
# n=7 and n=4 and others divisible by 3 check
for n in (3,4,7,8,11,12,15,16,19,20): print(n, (n*(n+1))%3, 'always div3' if sum(int(c) for k in range(1,n+1) for c in str(k))*2%3==0 else '')

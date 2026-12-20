import sys
def mu(m):
    r=1;p=2
    while p*p<=m:
        if m%p==0:
            m//=p
            if m%p==0: return 0
            r=-r
        p+=1
    return -r if m>1 else r
def I(n): return sum(mu(n//d)*2**d for d in range(1,n+1) if n%d==0)//n
for f in sys.argv[1:]:
    l=open(f).readline().split(); n=int(l[1]); c=int(l[3])
    print(n,c,I(n),'OK' if c==I(n) else 'FAIL')

from fractions import Fraction
def gmul(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gpow(a,m):
    r=(1,0)
    for _ in range(m): r=gmul(r,a)
    return r
def mobius(k):
    r=1;p=2
    while p*p<=k:
        if k%p==0:
            k//=p
            if k%p==0: return 0
            r=-r
        p+=1
    return -r if k>1 else r
z=(-1,-1); zb=(-1,1)
def psi(m,j):
    j%=4
    if j==0: return (2**m-1,0)
    if j==2: return (-1,0)
    w=gpow(z if j==1 else zb,m); return (-1-w[0],-w[1])
def pichi(n,j):
    s=(0,0)
    for k in range(1,n+1):
        if n%k: continue
        mu=mobius(k)
        if mu==0: continue
        p=psi(n//k,j*k); s=(s[0]+mu*p[0],s[1]+mu*p[1])
    return s  # = n * pi(n;chi_j)
ipow=[(1,0),(0,1),(-1,0),(0,-1)]
def counts(n):
    out=[]
    for e in range(4):
        s=(0,0)
        for j in range(4):
            c=ipow[(-j*e)%4]; p=gmul(c,pichi(n,j)); s=(s[0]+p[0],s[1]+p[1])
        assert s[1]==0 and s[0]%(4*n)==0
        out.append(s[0]//(4*n))
    return out
brute={}
for line in open('cnt3.txt'):
    t=list(map(int,line.split())); brute[t[0]]=t[1:]
ok=0
for n in range(1,25):
    c=counts(n)
    # classes by low bits: 1 ->e0, 1+t (3)->e1, 1+t^2 (5)->e2, 1+t+t^2 (7)->e3
    b=brute[n]; mine=[c[0],c[1],c[2],c[3]]
    if n==1: b=[b[0],b[1],b[2],b[3]]
    if mine!=b: print("MISMATCH",n,mine,b)
    else: ok+=1
print("formula == sieve for n=1..24:",ok,"/24")
pat={}
bad=0
for n in range(1,1201):
    c=counts(n); D=c[0]-c[1]; s='+' if D>0 else ('-' if D<0 else '0')
    pat.setdefault(n%8,set()).add(s)
print("sign of pi(n;1)-pi(n;1+t) per n mod 8, n=1..1200:",{k:sorted(v) for k,v in sorted(pat.items())})
ex=[n for n in range(1,1201) if (n%8==1 and counts(n)[0]!=counts(n)[1])]
print("n = 1 mod 8 non-ties:",ex)
# smallest margin check for the bound in the proof: 2n|D| vs 2^(n/2)
print("2nD/2^(n/2) for n=2..16:",[(n,round(2*n*(counts(n)[0]-counts(n)[1])/2**(n/2),3)) for n in range(2,17)])

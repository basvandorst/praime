import itertools, time
from gmpy2 import mpz, is_prime, invert, powmod, jacobi
from sympy import n_order, legendre_symbol
T0=time.time()
P=[5,7,73,97,241,433,577]
D={p:n_order(4,p) for p in P}
print(D, {p:legendre_symbol(-6,p) for p in P})
L=72
sols=[]
def rec(uncov,used,assign):
    if not uncov:
        sols.append(dict(assign));return
    m=min(uncov)
    for p in P:
        if p in used: continue
        r=m%D[p]
        assign[p]=r
        rec(uncov-{x for x in uncov if x%D[p]==r},used|{p},assign)
        del assign[p]
rec(frozenset(range(L)),frozenset(),{})
print("coverings:",len(sols))
M=1
for p in P: M*=p
def sqrt_mod(x,p):
    x%=p
    for r in range(p):
        if r*r%p==x: return r
cands=set()
for s in sols:
    roots=[]
    for p in P:
        r=s[p]
        v=(-pow(4,(-r)%D[p],p))%p*int(invert(6,p))%p
        sq=sqrt_mod(v,p)
        assert sq is not None
        roots.append([sq,(-sq)%p])
    for rs in itertools.product(*roots):
        a=0
        for p,rr in zip(P,rs):
            Mp=M//p; a=(a+rr*Mp*int(invert(Mp,p)))%M
        for t in range(6):
            aa=a+t*M
            if aa%2==1 and aa%3!=0: cands.add(aa);break
cands=sorted(cands)
print("M=",M,"ncand",len(cands),"smallest",cands[:3])
for a in cands:
    k=3*a*a
    assert all(any((k*2**n+1)%p==0 for p in P) for n in range(1,2000,2))
    hit=None
    for n in range(2,1200,2):
        N=mpz(k)*2**n+1
        if is_prime(N):
            hit=n;break
    print("a=",a,"k=",k,"first even n with k*2^n+1 prime:",hit,round(time.time()-T0,1),flush=True)
    if hit:
        # Proth proof
        N=mpz(k)*2**n+1
        for b in range(3,1000):
            if jacobi(b,N)==-1:
                print("Proth base",b,"a^((N-1)/2) == -1:",powmod(b,(N-1)//2,N)==N-1);break
        break
    if time.time()-T0>50: break

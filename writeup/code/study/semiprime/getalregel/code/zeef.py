# Kwadratische zeef (MPQS, a = q^2), pure Python, gebouwd als vervolg op de wortel-c-botsing:
# relaties (a x + b)^2 ≡ a·Q(x) (mod n) met Q(x) glad over een factorbasis, gevonden door te ZEVEN i.p.v. per k te testen,
# gecombineerd via GF(2) tot X^2 ≡ Y^2 -> ggd(X - Y, n).   Gebruik: python3 -I code/zeef.py <n>   of   python3 -I code/zeef.py --digits 40
import math, random, sys, time
def is_prime(n):
    if n<2: return False
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%a==0: return n==a
    d=n-1; s=0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
def next_prime(x):
    x+=1+(x%2==0)*0
    if x%2==0: x+=1
    while not is_prime(x): x+=2
    return x
def tonelli(n,p):
    n%=p
    if p==2: return n
    if pow(n,(p-1)//2,p)!=1: return None
    if p%4==3: return pow(n,(p+1)//4,p)
    q=p-1; s=0
    while q%2==0: q//=2; s+=1
    z=2
    while pow(z,(p-1)//2,p)!=p-1: z+=1
    m=s; c=pow(z,q,p); t=pow(n,q,p); r=pow(n,(q+1)//2,p)
    while t!=1:
        i=0; tt=t
        while tt!=1: tt=tt*tt%p; i+=1
        b=pow(c,1<<(m-i-1),p); m=i; c=b*b%p; t=t*c%p; r=r*b%p
    return r
def primes_upto(B):
    s=bytearray([1])*(B+1); s[0]=s[1]=0
    for i in range(2,int(B**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(B+1) if s[i]]

def params(d):
    tab=[(24,600,6000),(30,1500,20000),(34,2500,30000),(38,4000,45000),(42,7000,65000),(46,12000,90000),(50,20000,130000),(54,32000,180000),(60,60000,260000)]
    for D,B,M in tab:
        if d<=D: return B,M
    return 90000,350000

def factor_qs(n,verbose=True,log=sys.stderr):
    t0=time.time(); d=len(str(n)); B,M=params(d)
    fb=[p for p in primes_upto(B) if p==2 or pow(n,(p-1)//2,p)==1]
    roots=[tonelli(n,p) if p>2 else 1 for p in fb]
    logs=[round(math.log2(p)) for p in fb]
    L=60*B                       # grote-priem-grens voor partiële relaties
    need=len(fb)+12
    thr=int(math.log2(M)+math.log2(n)/2-1.7*math.log2(B))
    if verbose: print(f"[zeef] n heeft {d} cijfers; factorbasis {len(fb)} priemen (B={B}), M={M}, drempel {thr}",file=log,flush=True)
    rels=[]; partials={}; npoly=0; nfull=0; ncomb=0
    q=next_prime(math.isqrt(math.isqrt(2*n)//M)); 
    if q<=B: q=next_prime(B)
    while len(rels)<need:
        # polynoom: a=q^2, b^2 ≡ n (mod q^2)
        while pow(n,(q-1)//2,q)!=1: q=next_prime(q)
        a=q*q; t=tonelli(n,q); b=(t + q*(((n-t*t)//q)*pow(2*t,-1,q)%q))%a
        assert b*b%a==n%a
        if 2*b>a: b=a-b
        c=(b*b-n)//a
        npoly+=1
        sieve=bytearray(2*M)
        rts=[]
        for idx,p in enumerate(fb):
            if p==2 or a%p==0: rts.append(None); continue
            ainv=pow(a,-1,p); tp=roots[idx]
            x1=((tp-b)*ainv)%p; x2=((-tp-b)*ainv)%p
            rts.append((x1,x2)); lg=logs[idx]
            for r in ((x1,x2) if x1!=x2 else (x1,)):
                start=(r+M)%p
                for i in range(start,2*M,p): sieve[i]+=lg
        for i in range(2*M):
            if sieve[i]<thr: continue
            x=i-M; v=a*x*x+2*b*x+c
            if v==0: continue
            vec=0; exps={}
            if v<0: v=-v; vec|=1; exps[-1]=1
            for idx,p in enumerate(fb):
                if p==2:
                    while v%2==0: v//=2; exps[2]=exps.get(2,0)+1
                    continue
                if rts[idx] is None: continue
                if x%p==rts[idx][0] or x%p==rts[idx][1]:
                    while v%p==0: v//=p; exps[p]=exps.get(p,0)+1
            for p,e in exps.items():
                if p!=-1 and e%2: vec|=1<<(fb.index(p)+1)
            X=(a*x+b)%n
            if v==1:
                rels.append((X,vec,exps,q)); nfull+=1
            elif v<L:
                if v in partials:
                    X2,vec2,exps2,q2=partials[v]
                    e=dict(exps)
                    for p,k in exps2.items(): e[p]=e.get(p,0)+k
                    rels.append((X*X2%n,vec^vec2,e,q*q2*v)); ncomb+=1
                else: partials[v]=(X,vec,exps,q)
        if verbose and npoly%10==0: print(f"[zeef] {npoly} polynomen, {len(rels)}/{need} relaties ({nfull} vol, {ncomb} uit partiëlen, {len(partials)} partiëlen), {time.time()-t0:.0f}s",file=log,flush=True)
        q=next_prime(q)
    if verbose: print(f"[zeef] zeven klaar: {npoly} polynomen, {len(rels)} relaties in {time.time()-t0:.0f}s; lineaire algebra…",file=log,flush=True)
    # GF(2)-eliminatie met bitmasks; combo = bitmask van relatie-indices
    pivots={}
    for i,(X,vec,exps,mult) in enumerate(rels):
        v=vec; combo=1<<i
        while v:
            hb=v.bit_length()-1
            if hb in pivots:
                pv,pc=pivots[hb]; v^=pv; combo^=pc
            else:
                pivots[hb]=(v,combo); break
        if v==0:
            Xp=1; Yp=1; E={}
            j=0; cb=combo
            while cb:
                if cb&1:
                    X_,vec_,exps_,mult_=rels[j]; Xp=Xp*X_%n; Yp=Yp*mult_%n
                    for p,e in exps_.items(): E[p]=E.get(p,0)+e
                cb>>=1; j+=1
            for p,e in E.items():
                assert e%2==0
                if p==-1: Yp=Yp*pow(-1,e//2,n)%n
                else: Yp=Yp*pow(p,e//2,n)%n
            assert (Xp*Xp-Yp*Yp)%n==0
            for g in (math.gcd(Xp-Yp,n),math.gcd(Xp+Yp,n)):
                if 1<g<n:
                    if verbose: print(f"[zeef] factor gevonden na {time.time()-t0:.1f}s: {g}",file=log,flush=True)
                    return g,time.time()-t0,npoly,len(rels)
    return None,time.time()-t0,npoly,len(rels)

def random_semiprime(digits):
    h=digits//2
    while True:
        p=next_prime(random.randrange(10**(h-1),10**h)); q=next_prime(random.randrange(10**(digits-h-1),10**(digits-h)))
        if p!=q and len(str(p*q))==digits: return p*q,p,q

if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[1]=='--digits':
        random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
        n,p,q=random_semiprime(int(sys.argv[2])); print(f"n = {n} = {p} × {q}")
    else: n=int(sys.argv[1])
    g,dt,npoly,nr=factor_qs(n)
    if g: print(f"n = {n}\n  = {g} × {n//g}\n  f = (p+q)/2 = {(g+n//g)//2}\n  tijd {dt:.1f} s, {npoly} polynomen, {nr} relaties")
    else: print("geen factor gevonden")

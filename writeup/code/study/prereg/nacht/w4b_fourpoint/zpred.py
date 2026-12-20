import sys, math
W2A='/home/bas/tien-experimenten/nacht/w2a_twinlag/'
def mob(n):
    r,d=1,2
    while d*d<=n:
        if n%d==0:
            n//=d
            if n%d==0: return 0
            r=-r
        d+=1
    return -r if n>1 else r
def Icount(n): return sum(mob(k)*2**(n//k) for k in range(1,n+1) if n%k==0)//n
def deg(a): return a.bit_length()-1
def pmod(a,p):
    dp=deg(p)
    while a and deg(a)>=dp: a^=p<<(deg(a)-dp)
    return a
def irreducibles(maxd):
    out=[]
    for d in range(2,maxd+1):
        for f in range(1<<d,2<<d):
            if all(pmod(f,q) for q in out+[2,3] if 2*deg(q)<=d): out.append(f)
    return out
def load(fn,nmin):
    rows={}
    for line in open(fn):
        L=line.split(); d=int(L[0]); D=int(L[1]); Phi=int(L[2]); r=int(L[4])
        bars=[i for i,x in enumerate(L) if x=='|']
        C=[float(x) for x in L[bars[1]+1:]]
        rows[d]=dict(D=D,Phi=Phi,r=r,C={nmin+x:C[4*x] for x in range(len(C)//4)})
    return rows
def factor(d,irr):
    fs=[]
    for q in irr:
        if 2*deg(q)>deg(d): break
        if pmod(d,q)==0: fs.append(q); d=pmodq(d,q)
    if deg(d)>=1: fs.append(d)
    return fs
def pdiv(a,b):
    q=0; db=deg(b)
    while a and deg(a)>=db:
        s=deg(a)-db; q|=1<<s; a^=b<<s
    return q
def pmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
    return r
def pmodq(d,q): return pdiv(d,q)
def build():
    rows=load(W2A+'z12.txt',17); rows.update(load(W2A+'z13.txt',17))
    r28=load(W2A+'n28/z12_28.txt',24); r28.update(load(W2A+'n28/z13_28.txt',24))
    for d in rows:
        for n,v in r28[d]['C'].items():
            if n in rows[d]['C'] and abs(rows[d]['C'][n]-v)>1e-6*max(1,abs(v)): print("MISMATCH",d,n,rows[d]['C'][n],v)
            rows[d]['C'][n]=v
    irr=irreducibles(13)
    for d in rows:
        fs=[]; x=d
        for q in irr:
            if deg(q)>deg(x): break
            if pmod(x,q)==0: fs.append(q); x=pdiv(x,q)
        assert x==1, (d,x)
        rows[d]['fac']=fs
    return rows
def divisors(fs):
    out=[1]
    for q in fs: out+= [pmul(o,q) for o in out]
    return out
def kaplin_by_deg(rows,n,C=None):
    I=Icount(n); N=2**(n-2); base=I*I/2**n; nadm=N-1
    pre=4.0/N/(nadm*base)
    out={}
    for d,r in rows.items():
        Phi=r['Phi']; s=0.0
        for fs in [r['fac']]:
            for e in divisors(fs):
                if e==1: continue
                Ce=(C or (lambda e,n: rows[e]['C'][n]))(e,n)
                s+=2**deg(e)*Ce
        out[r['D']]=out.get(r['D'],0)+pre*I*I/Phi**3*s
    return out
if __name__=='__main__':
    rows=build()
    import tab
    for n in range(17,26):
        d=tab.parse(f'train/dec_{n}.txt')
        z=kaplin_by_deg(rows,n)
        T=n//2-1
        print(n, ' '.join(f"{D}:{z[D]:.6f}/{d['deg'][D][1]:.6f}" for D in range(3,T+1)), " maxrel %.2e"%max(abs(z[D]/d['deg'][D][1]-1) for D in range(3,T+1)))

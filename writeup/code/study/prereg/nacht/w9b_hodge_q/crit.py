import sys, gzip
from np import params, newton
from lawg import Gg
def field(q):
    p,r=params(q)
    mod={4:[1,1],8:[1,1,0],9:[1,0]}.get(q)
    def dig(x): return [(x//p**i)%p for i in range(r)]
    def und(v): return sum(c*p**i for i,c in enumerate(v))
    A=[[und([(x+y)%p for x,y in zip(dig(a),dig(b))]) for b in range(q)] for a in range(q)]
    M=[[0]*q for _ in range(q)]
    for a in range(q):
        for b in range(q):
            da,db=dig(a),dig(b); C=[0]*(2*r)
            for i in range(r):
                for k in range(r): C[i+k]=(C[i+k]+da[i]*db[k])%p
            for i in range(2*r-2,r-1,-1):
                c=C[i]; C[i]=0
                for k in range(r): C[i-r+k]=(C[i-r+k]-c*mod[k])%p
            M[a][b]=und(C[:r])
    return A,M
def run(fn):
    op=gzip.open if fn.endswith('.gz') else open
    data={}
    for line in op(fn,'rt'):
        a=list(map(int,line.split()))
        q,d,P,j,osz,even=a[:6]
        data.setdefault(P,[]).append((j,even,a[6:]))
    p,r=params(q); A,Mt=field(q); NEG=[[b for b in range(q) if A[a][b]==0][0] for a in range(q)]
    Q=q**d; N=Q-1
    def dec(x): return [(x//q**i)%q for i in range(d)]
    def enc(v): return sum(c*q**i for i,c in enumerate(v))
    agree=0; total=0; dis=[]
    for P,rows in data.items():
        Pc=dec(P)+[1]
        def mul(u,v):
            a,b=dec(u),dec(v); t=[0]*(2*d-1)
            for i in range(d):
                if a[i]:
                    for k in range(d): t[i+k]=A[t[i+k]][Mt[a[i]][b[k]]]
            for i in range(2*d-2,d-1,-1):
                c=t[i]
                if c:
                    for k in range(d+1): t[i-d+k]=A[t[i-d+k]][NEG[Mt[c][Pc[k]]]]
            return enc(t[:d])
        for g in range(q,Q):
            x=1; log={}; ok=True
            for e in range(N):
                if x in log: ok=False; break
                log[x]=e; x=mul(x,g)
            if ok: break
        exp=[0]*N
        for x,e in log.items(): exp[e]=x
        add=lambda u,v: enc([A[a][b] for a,b in zip(dec(u),dec(v))])
        def Z(k):
            n=Gg(k,q,d); s=0
            for f in range(q**n):
                e=f+q**n
                s=add(s,exp[(log[e]*k)%N])
            return s
        for j,even,vals in rows:
            sl=[s/r for s in newton(vals)]; a=Gg(N-j,q,d)-even; b=Gg(j,q,d)-even
            miss=not(sl.count(0)==a and sl.count(1)==b)
            pred=(Z(N-j)==0) or (Z(j)==0)
            total+=1; agree+=(miss==pred)
            if miss!=pred: dis.append((P,j))
    print(f"E8 {fn}: q={q} d={d} pairs={total} agree={agree} disagree={len(dis)} {dis[:5]}")
for fn in sys.argv[1:]: run(fn)

from lib import clmul
def pmod(a,b):
    db=b.bit_length()
    while a.bit_length()>=db: a^=b<<(a.bit_length()-db)
    return a
def deriv(f):
    r=0;i=1
    while f>>i:
        if (f>>i)&1 and i&1: r|=1<<(i-1)
        i+=1
    return r
def gcd(a,b):
    while b: a,b=b,pmod(a,b)
    return a
def squarefree(f):
    d=deriv(f)
    if d==0: return False
    return gcd(f,d)==1
def nfactors_sqfree(f):
    n=f.bit_length()-1
    rows=[]
    x2=pmod(4,f) if n>2 else pmod(4,f)
    cur=1
    for i in range(n):
        rows.append(cur^(1<<i))
        cur=pmod(clmul(cur,x2),f) if i<n-1 else cur
    # rank over F2
    rank=0; piv={}
    for v in rows:
        for p in sorted(piv,reverse=True):
            if v>>p&1: v^=piv[p]
        if v: piv[v.bit_length()-1]=v; rank+=1
    return n-rank
def compose(F,L):
    r=0;p=1
    while F:
        if F&1: r^=p
        p=clmul(p,L);F>>=1
    return r
if __name__=='__main__':
    import subprocess,os
    bad=0;tot=0
    for n in range(1,15):
        subprocess.run(['./chow',str(n),'bits','b_tmp.bin'],check=True,capture_output=True)
        b=open('b_tmp.bin','rb').read()
        for low in range(1<<n):
            f=(1<<n)|low; c=b[low]
            sq=bool(c&1)
            if squarefree(f)!=sq: bad+=1
            if sq:
                r=nfactors_sqfree(f)
                if ((r&1)==1)!=bool(c&2): bad+=1
            tot+=1
    os.remove('b_tmp.bin')
    print('berlekamp validated on',tot,'polys, mismatches',bad)

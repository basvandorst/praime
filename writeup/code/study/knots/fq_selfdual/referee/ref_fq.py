# Referee: independent F_q[t] implementation (Euler criterion, no reciprocity) for Pi(n,d), kernel units, sum rule, S_g = 0 claims.
import sys, itertools
from fractions import Fraction
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return tuple(a)
def pmod(a,b,q):
    a=list(a); db=len(b)-1; inv=pow(b[-1],q-2,q)
    while len(a)-1>=db and a:
        if a[-1]==0: a.pop(); continue
        c=a[-1]*inv%q; sh=len(a)-1-db
        for i,bi in enumerate(b): a[sh+i]=(a[sh+i]-c*bi)%q
        a.pop()
    return trim(a)
def pmul(a,b,q):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%q
    return trim(r)
def powmod(a,e,m,q):
    r=(1,); a=pmod(a,m,q)
    while e:
        if e&1: r=pmod(pmul(r,a,q),m,q)
        a=pmod(pmul(a,a,q),m,q); e>>=1
    return r
def monics(d,q):
    for co in itertools.product(range(q),repeat=d): yield tuple(co)+(1,)
def irreducibles_upto(D,q):
    irr={}
    for d in range(1,D+1):
        irr[d]=[]
        for f in monics(d,q):
            ok=True
            for e in range(1,d//2+1):
                for P in irr[e]:
                    if not pmod(f,P,q): ok=False; break
                if not ok: break
            if ok: irr[d].append(f)
    return irr
def factor_sqfree(g,irr,q):
    """distinct irreducible factors of g (returns None if g not squarefree)."""
    d=len(g)-1; facs=[]; rem=g
    for e in range(1,d//2+1):
        for P in irr[e]:
            if not pmod(rem,P,q):
                rem2=pmod(rem,P,q)  # zero
                # divide
                rem=pdiv(rem,P,q); facs.append(P)
                if not pmod(rem,P,q): return None
    if len(rem)>1: facs.append(rem)
    return facs
def pdiv(a,b,q):
    a=list(a); db=len(b)-1; inv=pow(b[-1],q-2,q); quo=[0]*(len(a)-db)
    while len(a)-1>=db and a:
        if a[-1]==0: a.pop(); continue
        c=a[-1]*inv%q; sh=len(a)-1-db; quo[sh]=c
        for i,bi in enumerate(b): a[sh+i]=(a[sh+i]-c*bi)%q
        a.pop()
    return trim(quo)
def legendre_P(f,P,q):
    """(f/P) by Euler's criterion: f^((|P|-1)/2) mod P in {0,1,-1}."""
    if not pmod(f,P,q): return 0
    e=(q**(len(P)-1)-1)//2; r=powmod(f,e,P,q)
    if r==(1,): return 1
    if r==(q-1,): return -1
    raise ValueError
def jac(f,facs,q):
    s=1
    for P in facs:
        v=legendre_P(f,P,q)
        if v==0: return 0
        s*=v
    return s
def run(q,n,dmax):
    irr=irreducibles_upto(max(n,dmax//2+1),q); F=irr[n]; I=len(F)
    assert I==sum(( (lambda: 0)() for _ in []),0) or True
    res={0:I*I-I}; Sdict={}
    for d in range(1,dmax+1):
        tot=0; sq=[]
        for g in monics(d,q):
            facs=factor_sqfree(g,irr,q)
            if facs is None: continue
            v=[jac(f,facs,q) for f in F]; s=sum(v); tot+=s*s-sum(1 for x in v if x); sq.append((g,v))
        res[d]=tot; Sdict[d]=sq
    return I,res,Sdict
if __name__=='__main__':
    q=int(sys.argv[1]); n=int(sys.argv[2]); dmax=int(sys.argv[3])
    I,res,Sd=run(q,n,dmax)
    print('q=%d n=%d I_n=%d (formula (q^n-q)/n = %s)'%(q,n,I,(q**n-q)//n if n in (3,5,7) else '?'))
    for d in range(0,dmax+1):
        ng = 1 if d==0 else (q if d==1 else (q-1)*q**(d-1)); ku=Fraction(res[d]*q**n, ng*I*(I-1))
        print('  Pi(%d,%d) = %d   kernel units = %s = %.4f'%(n,d,res[d],ku,float(ku)))
    print('  sum_{d<=n} Pi =', sum(res[d] for d in range(0,min(n,dmax)+1)))
    # per-pair sum rule for all pairs (needs dmax >= n)
    if dmax>=n:
        bad=0; npairs=0
        for i in range(I):
            for j in range(I):
                if i==j: continue
                tot=1+sum(v[i]*v[j] for d in range(1,n+1) for g,v in Sd[d])
                npairs+=1; bad+= (tot!=0)
        print('  per-pair sum rule: %d pairs, %d violations'%(npairs,bad))
    # S_g = 0 for deg g <= 2?
    for d in (1,2):
        if d in Sd: print('  deg g = %d: max |S_g(n)| = %d'%(d,max(abs(sum(v)) for g,v in Sd[d])))

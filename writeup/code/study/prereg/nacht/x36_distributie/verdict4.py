import math,os
PHI0=0.0268
def load(fn):
    R={}
    if not os.path.exists(fn): return R
    for l in open(fn):
        a=l.split()
        if not a or a[0]!='WIN': continue
        d=dict(zip(a[1::2],a[2::2]))
        R.setdefault(int(d['NP']),[]).append(dict(I=int(d['I']),phi=float(d['phi']),rK=float(d['r_K']),cK=float(d['c_K']),ctot=float(d['c_tot']),eb=float(d['epsbarN'])))
    return R
def ms(v):
    n=len(v);m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1)) if n>1 else 0.0
    return m,sd,sd/math.sqrt(n),n
def table(q,n):
    R=load('d4_%d_%d.txt'%(q,n));S={}
    for NP in sorted(R):
        v=R[NP];p=ms([r['phi'] for r in v]);I=ms([r['I'] for r in v]);S[NP]=p
        print('q %d n %d N %2d: intervals %3d  I %.1f (sd %.1f)  phi %+.5f +- %.5f (sd %.5f)  r_K %+.3f  c_K %+.3f  c_tot %+.3f  N x mean pair excess %+.3f'%(q,n,NP,p[3],I[0],I[1],p[0],p[2],p[1],ms([r['rK'] for r in v])[0],ms([r['cK'] for r in v])[0],ms([r['ctot'] for r in v])[0],ms([r['eb'] for r in v])[0]))
    return S
S=table(3,9)
if 10 in S and 13 in S and 11 in S:
    p1,s1=S[10][0],max(S[10][2],S[11][2]);pL,sL=S[13][0],S[13][2]
    if p1<=0.25*PHI0 and p1+2.58*s1<=PHI0: v='ORIGIN'
    elif p1>=0.65*PHI0 and pL<=p1-2.58*math.sqrt(s1*s1+sL*sL): v='PINNED TOTAL'
    else: v='UNDECIDED'
    print('VERDICT q = 3, n = 9: phi(N = 10) = %.5f +- %.5f (se taken from N = 11 if larger), phi(N = 13) = %.5f +- %.5f, thresholds %.5f / %.5f -> %s'%(p1,s1,pL,sL,0.25*PHI0,0.65*PHI0,v))
else: print('VERDICT q = 3: NOT RUN / INCOMPLETE')
S5=table(5,6)
if not S5: print('q = 5: not run')

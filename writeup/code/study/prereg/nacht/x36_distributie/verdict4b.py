import math,os
PHI0=0.0268
def load(fn):
    R={}
    if not os.path.exists(fn): return R
    for l in open(fn):
        a=l.split()
        if not a or a[0]!='WIN': continue
        d=dict(zip(a[1::2],a[2::2]))
        R.setdefault(int(d['NP']),[]).append(float(d['phi']))
    return R
def ms(v):
    n=len(v);m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1)) if n>1 else 0.0
    return m,sd/math.sqrt(n),n
T={}
for n in (5,7,8,9,10,11):
    R=load('d4b_3_%d.txt'%n) if n!=9 else load('d4_3_9.txt')
    if n==9: R[9]=[0.02848660]
    line='q 3 n %2d:'%n
    for k in (0,1,2,4):
        if n+k in R:
            m,se,c=ms(R[n+k]);T[(n,k)]=m;line+='  N=n+%d: %+.5f +- %.5f (%d)'%(k,m,se,c)
        else: line+='  N=n+%d: not run'%k
    print(line)
def pool(k,ns):
    v=[T[(n,k)]/PHI0 for n in ns if (n,k) in T]
    if len(v)<2: return None
    return ms(v)
NS=(5,7,8,10,11)
P0=pool(0,NS);P1=pool(1,NS);P2=pool(2,NS);P4=pool(4,(5,7,8))
for nm,p in (('n (origin, gate side)',P0),('n+1',P1),('n+2',P2),('n+4 (n = 5, 7, 8)',P4)):
    print('pooled over fresh n (not 9), phi/0.0268 at N = %s: %s'%(nm,'not run' if p is None else '%.3f +- %.3f (n %d)'%p))
if P1 and P2 and P4 and P1[2]==5:
    r1,s1=P1[0],P1[1];r4,s4=P4[0],P4[1]
    if r1<=0.25 and r1+2.58*s1<=1: v='ORIGIN'
    elif r1>=0.65 and r4<=r1-2.58*math.sqrt(s1*s1+s4*s4): v='PINNED TOTAL'
    else: v='UNDECIDED'
    fade=0.35<=r1<=0.80 and 0.15<=P2[0]<=0.65 and r1>P2[0] and r4<=0.25
    print('VERDICT 4b (brief rule on pooled values): %s; my forecast FADE (R1 in [0.35, 0.80], R2 in [0.15, 0.65], R1 > R2, R4 <= 0.25): %s'%(v,'PASS' if fade else 'FAIL'))
else: print('VERDICT 4b: NOT RUN / INCOMPLETE')

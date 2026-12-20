import math,sys
def primes_to(z):
    return [p for p in range(3,z+1,2) if all(p%q for q in range(3,int(p**.5)+1,2))]
def cellsD(x,z0):
    ps=primes_to(z0);w=2.0;base=2.0
    for l in ps:w*=l/(l-1);base*=l*(l-2)/((l-1)**2)
    N=x//2;S=[base]*N
    for l in ps:
        r=(l/(l-1))/(l*(l-2)/((l-1)**2))
        for j in range(0,N,l):S[j]*=r
    D=[[0.0,0.0] for g in range(4)]
    for j in range(1,N):
        bb=32*j//N;g=0 if bb<4 else 1 if bb<9 else 2 if bb<16 else 3
        D[g][1 if j%3==0 else 0]+=2*w*w*S[j]*(N-j)
    return D
def load(f):
    R=[]
    for l in open(f):
        a=l.split();i=a.index('C');v=[float(q) for q in a[i+1:i+9]]
        R.append([[v[2*g],v[2*g+1]] for g in range(4)])
    return R
def one(x,z0,out,Dd='c8'):
    T=load(f'{Dd}/tr_{x}_{z0}.txt');P=load(f'{Dd}/pin_{x}_{z0}.txt')[0];n=len(T);D=cellsD(x,z0)
    def grp(sel):
        d=sum(D[g][c] for g,c in sel)
        v=[sum(t[g][c] for g,c in sel) for t in T];m=sum(v)/n;sd=math.sqrt(sum((a-m)**2 for a in v)/(n-1));p=sum(P[g][c] for g,c in sel)
        return 100*(m-p)/d,100*sd/d,p/m,(m-p),d
    res={}
    for g in range(4):res['B%d'%(g+1)]=grp([(g,0),(g,1)])
    res['3 not| h']=grp([(g,0) for g in range(4)]);res['3 | h']=grp([(g,1) for g in range(4)]);res['total']=grp([(g,c) for g in range(4) for c in range(2)])
    print('x=2^%d z0=%d n=%d  origin deficit of sum (E - L_2310)^2 in percent of the D of the cell (translate sd) [pinned/mean]:'%(round(math.log2(x)),z0,n),file=out)
    print('   '+'; '.join('%s %+.3f (%.3f) [%.3f]'%(k,res[k][0],res[k][1],res[k][2]) for k in res),file=out)
    print('   B4/B1 = %.2f (primes 0.30);  (3 not| h)/(3 | h) = %.2f (primes 1.63)'%(res['B4'][0]/res['B1'][0],res['3 not| h'][0]/res['3 | h'][0]),file=out)
    return res
if __name__=='__main__':
    f=open('verdict_x35_8.txt','w')
    class Tee:
        def write(self,s):sys.stdout.write(s);f.write(s)
    out=Tee()
    R=[one(x,z0,out) for x,z0 in ((262144,101),(1048576,101),(1048576,151))]
    def pooled(k):
        return sum(r[k][3] for r in R)/sum(r[k][4] for r in R)
    A=pooled('B4')/pooled('B1');B=pooled('3 not| h')/pooled('3 | h')
    print('pooled over the three cases (sum of deficits / sum of D): B1 %.3f B2 %.3f B3 %.3f B4 %.3f percent; 3 not| h %.3f, 3 | h %.3f'%tuple(100*pooled(k) for k in ('B1','B2','B3','B4','3 not| h','3 | h')),file=out)
    print('P8a band profile: B4/B1 = %.2f (rule < 0.7; primes 0.30) -> %s'%(A,'PASS' if A<0.7 else 'FAIL'),file=out)
    print('P8b class weight: (3 not| h)/(3 | h) = %.2f (rule in [1.2, 2.2]; primes 1.63; weight of D alone would give 1.0) -> %s'%(B,'PASS' if 1.2<=B<=2.2 else 'FAIL'),file=out)

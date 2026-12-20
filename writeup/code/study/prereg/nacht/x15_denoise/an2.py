import math
exec(open('tab15.py').read())
R=[row(x) for x in TRAIN]
a,b=1.3203388914270233,25.13633931694903
def sol(A,y,w):
    n=len(A[0]);M=[[sum(w[k]*A[k][i]*A[k][j] for k in range(len(y))) for j in range(n)] for i in range(n)];v=[sum(w[k]*A[k][i]*y[k] for k in range(len(y))) for i in range(n)]
    for i in range(n):
        p=M[i][i]
        for j in range(i+1,n):
            f=M[j][i]/p
            for k2 in range(n):M[j][k2]-=f*M[i][k2]
            v[j]-=f*v[i]
    s=[0]*n
    for i in reversed(range(n)):s[i]=(v[i]-sum(M[i][j]*s[j] for j in range(i+1,n)))/M[i][i]
    return s
for r in R:
    x=r['x'];r['g']=x*x/r['D'];L=math.log(x)
    r['s2']=0.0**2+r['se']**2+(6.5/math.sqrt(x))**2
for q in (2,6,30,210,2310):
    K=[r[f'V{q}']/r['g'] for r in R]
    big=[r for r in R if r['x']>=2**20]
    Kb=[r[f'V{q}']/r['g'] for r in big]
    mK=sum(Kb)/len(Kb);sK=math.sqrt(sum((k-mK)**2 for k in Kb)/(len(Kb)-1))
    print(f"Q={q}: K=V D/x^2 all: "+" ".join(f"{k:.3f}" for k in K)+f"\n   x>=2^20 mean {mK:.3f} sd {sK:.3f}")
    for r in R:r['f']=r[f'V{q}']-mK*r['g']
    for sub,name in ((R,'all'),(big,'x>=2^20')):
      for fx in ('ab','free'):
        # fit kappa-m0 = c0*w1 + c1*w1/L + lam*f   (free) or residual about M_ab with lam*f
        if fx=='ab':
            A=[[r['f']] for r in sub];y=[r['kappa']-r['m0']-(a+b/math.log(r['x']))*r['w1'] for r in sub]
        else:
            A=[[r['w1'],r['w1']/math.log(r['x']),r['f']] for r in sub];y=[r['kappa']-r['m0'] for r in sub]
        w=[1/(0.003**2+r['s2']) for r in sub]
        s=sol(A,y,w);res=[y[k]-sum(A[k][i]*s[i] for i in range(len(s))) for k in range(len(y))]
        s0=sol([row_[:-1] for row_ in A],y,w) if len(A[0])>1 else []
        res0=[y[k]-sum(A[k][i]*s0[i] for i in range(len(s0))) for k in range(len(y))]
        rms=lambda v:math.sqrt(sum(t*t for t in v)/len(v))
        print(f"   {name:8s} {fx:4s} lam={s[-1]:.3f} params={[round(t,3) for t in s[:-1]]}  rms before {rms(res0):.5f} after {rms(res):.5f}")

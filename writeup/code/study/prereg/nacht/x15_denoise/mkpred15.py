import math,json,sys,datetime
exec(open('tab15.py').read())
Q0=2310
LAM=1.0
XMIN=2**20
def solve(A,y,w):
    n=len(A[0]);M=[[sum(w[k]*A[k][i]*A[k][j] for k in range(len(y))) for j in range(n)] for i in range(n)];v=[sum(w[k]*A[k][i]*y[k] for k in range(len(y))) for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            f=M[j][i]/M[i][i]
            for k2 in range(n):M[j][k2]-=f*M[i][k2]
            v[j]-=f*v[i]
    s=[0]*n
    for i in reversed(range(n)):s[i]=(v[i]-sum(M[i][j]*s[j] for j in range(i+1,n)))/M[i][i]
    return s
tr=[row(x,(Q0,)) for x in TRAIN if x>=XMIN]
K=sum(r[f'V{Q0}']*r['D']/r['x']**2 for r in tr)/len(tr)
def corr(r):return r['kappa']-LAM*(r[f'V{Q0}']-K*r['x']**2/r['D'])
for r in tr:r['kc']=corr(r);r['pp']=6.5/math.sqrt(r['x'])
def fit(basis,sd):
    A=[[g*r['w1'] for g in basis(r['x'])] for r in tr];y=[r['kc']-r['m0'] for r in tr]
    w=[1/(sd**2+r['se']**2+r['pp']**2) for r in tr]
    return solve(A,y,w)
sd=0.002
for it in range(5):
    a,b=fit(lambda x:[1.0,1/math.log(x)],sd)
    res=[r['kc']-r['m0']-(a+b/math.log(r['x']))*r['w1'] for r in tr]
    rms=math.sqrt(sum(t*t for t in res)/len(res));sd=rms*math.sqrt(len(res)/(len(res)-2))
B=fit(lambda x:[1/math.log(x)],sd)[0]
c0=fit(lambda x:[1.0],sd)[0]
names=['M_const','M_ab2','M_B2','M_c02','M_ab_x5']
cf=[lambda x:3.0,lambda x:a+b/math.log(x),lambda x:B/math.log(x),lambda x:c0,lambda x:1.3203388914270233+25.13633931694903/math.log(x)]
C={'Q0':Q0,'lam':LAM,'K':K,'a2':a,'b2':b,'B2':B,'c02':c0,'sig_dev2':sd,'train_rms_ab2':rms}
if sys.argv[1]=='constants':
    print(json.dumps(C))
    for r in tr:
        x=r['x'];L=math.log(x)
        print(f"{x:>10} kc={r['kc']:.5f} f={r['kappa']-r['kc']:+.5f} c_corr={(r['kc']-r['m0'])/r['w1']:.3f} c_raw={(r['kappa']-r['m0'])/r['w1']:.3f} res_ab2={r['kc']-r['m0']-(a+b/L)*r['w1']:+.5f} res_3={r['kc']-r['m0']-3*r['w1']:+.5f}")
    chi=[sum((r['kc']-r['m0']-f(r['x'])*r['w1'])**2/(sd**2+r['se']**2+r['pp']**2) for r in tr) for f in cf]
    print('training chi2 (corrected, n=%d): '%len(tr)+' '.join(f'{n}={c:.2f}' for n,c in zip(names,chi)))
    sys.exit()
x=int(sys.argv[1])
h=rd(f'hl/hl{x}.txt');D=diag_th(x)
t3=h['n3x2_hl']/D;t4=h['d4_est']/D;w1=2*h['sumS2W']/D;smc=h['d4_se']/D
m0=1+t3+t4
s=math.sqrt(sd**2+smc**2+(abs(m0+3*w1-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
s_raw=math.sqrt(0.0045**2+smc**2+(abs(m0+3*w1-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
p={'x':x,'registered':datetime.datetime.utcnow().strftime('%Y-%m-%d %H:%M:%S UTC'),'constants':C,'t3':t3,'t4':t4,'w1':w1,'m0':m0,'smc':smc,'sigma':s,'sigma_raw':s_raw,'models':names,'kappa':[m0+f(x)*w1 for f in cf],'c':[f(x) for f in cf]}
json.dump(p,open(f'PRED_{x}.json','w'),indent=1)
print(json.dumps(p))

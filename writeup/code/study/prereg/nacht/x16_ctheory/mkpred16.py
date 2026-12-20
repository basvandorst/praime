import math,json,sys,datetime,os
from known import rd,hfile,B_HALF,BZ,G,L2P
exec(open('ana.py').read().split('xs=')[0])
NEW=[300000000,380000000,480000000]
XS=[2**e for e in range(20,26)]+[10**7,2*10**7,3*10**7,2**26,10**8,2**27,2**28,340000000,430000000,536870912,300000000]
DEG=3
SIG_DEV=0.0045
def f(x):
    u=1/math.log(x);return [u**i for i in range(DEG+1)]
def inv(M):
    n=len(M);A=[r[:]+[float(i==j) for j in range(n)] for i,r in enumerate(M)]
    for i in range(n):
        p=A[i][i];A[i]=[v/p for v in A[i]]
        for r in range(n):
            if r!=i:
                q=A[r][i];A[r]=[a-q*b for a,b in zip(A[r],A[i])]
    return [r[n:] for r in A]
def wfit(key,sekey):
    rows=[]
    for x in XS:
        h=rd(hfile(x));D=diag_th(x)
        rows.append((f(x),h[key]/D,(h[sekey]/D)**-2 if sekey else 1.0))
    n=DEG+1
    M=[[sum(w*a[i]*a[j] for a,y,w in rows) for j in range(n)] for i in range(n)]
    b=[sum(w*a[i]*y for a,y,w in rows) for i in range(n)]
    Mi=inv(M);co=[sum(Mi[i][j]*b[j] for j in range(n)) for i in range(n)]
    chi=sum(w*(y-sum(c*v for c,v in zip(co,a)))**2 for a,y,w in rows)
    return co,Mi,chi,len(rows)
def theory(x):
    out={}
    for key,se in (('n3x2_hl',None),('sumS2W',None),('d4_est','d4_se')):
        co,Mi,chi,n=wfit(key,se);v=f(x)
        out[key]=sum(c*a for c,a in zip(co,v))
        if se:
            var=sum(v[i]*Mi[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))
            out['sfit']=math.sqrt(var*max(1.0,chi/(n-DEG-1)));out['chi2_fit']=chi;out['nfit']=n
    return out
def c_bulk(x):
    L=math.log(x)
    sw=x*x/2-0.5*x*L+0.5*(1-G-L2P)*x
    return 2*(B_HALF*x/sw)*(2.0/3.0)*x
C_ZETA=2*BZ
def c_models(x):
    cb=c_bulk(x)
    return {'M_th':cb+C_ZETA,'M_bulk':cb,'M_const':3.0,'M_emp':2.748,'M_ab':1.3203388914270233+25.13633931694903/math.log(x)}
if __name__=='__main__':
    if not all(os.path.exists(hfile(x)) for x in XS):sys.exit('missing hl file')
    allp={'registered':datetime.datetime.utcnow().strftime('%Y-%m-%d %H:%M:%S UTC'),'b':B_HALF,'c_zeta':C_ZETA,'pred':[]}
    for x in NEW:
        t=theory(x);D=diag_th(x)
        t3=t['n3x2_hl'];t4=t['d4_est'];w1=2*t['sumS2W'];m0=1+t3+t4
        cm=c_models(x);k={m:m0+c*w1 for m,c in cm.items()}
        s=math.sqrt(SIG_DEV**2+t['sfit']**2+(abs(k['M_th']-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
        allp['pred'].append({'x':x,'t3':t3,'t4':t4,'w1':w1,'m0':m0,'sfit':t['sfit'],'chi2_fit':t['chi2_fit'],'nfit':t['nfit'],'sigma':s,'c':cm,'kappa':k})
    json.dump(allp,open(sys.argv[1] if len(sys.argv)>1 else 'PRED16.json','w'),indent=1)
    print(json.dumps(allp,indent=1))

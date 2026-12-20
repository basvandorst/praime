import math,sys,glob
import verdict1 as v
def per_seed(x,z,exact,D='c1'):
    rows,w,bse,M=v.engine(x,z,exact,D)
    d=sum(r['d'] for r in rows);t3=sum(r['t3'] for r in rows);t4=sum(r['t4'] for r in rows);w1=sum(r['w1'] for r in rows)
    out={}
    for f in glob.glob(f'{D}/r_{x}_{z}/s*.txt'):
        e=v.rde(f);s=int(f.split('/s')[-1][:-4])
        E2=sum(e['bin'][i][0] for i in range(32));L2=sum(e['bin'][i][4] for i in range(32));HL2=sum(e['bin'][i][6] for i in range(32))
        out[s]=(-100*(E2-L2+HL2-d-t3-t4)/d,(E2-d-t3-t4)/w1,(L2-HL2)/w1)
    eng=(100*bse[4]/d,bse[4]/w1) if not exact else (0.0,0.0)
    return out,eng
def pooled(cases,exact,k=0):
    P=[per_seed(x,z,exact) for x,z in cases]
    n=len(P)
    # pooled = mean over x of per-x means; variance with cross-x covariance from common seeds
    means=[sum(a[k] for a in p.values())/len(p) for p,_ in P]
    var=0.0
    for i in range(n):
        for j in range(n):
            pi,pj=P[i][0],P[j][0]
            com=sorted(set(pi)&set(pj))
            mi=sum(pi[s][k] for s in com)/len(com);mj=sum(pj[s][k] for s in com)/len(com)
            cov=sum((pi[s][k]-mi)*(pj[s][k]-mj) for s in com)/(len(com)-1)
            var+=cov*len(com)/(len(pi)*len(pj))
    eng=sum(p[1][0 if k==0 else 1]**2 for p in P) if k<2 else 0.0
    corr=[]
    for i in range(n):
        for j in range(i+1,n):
            pi,pj=P[i][0],P[j][0];com=sorted(set(pi)&set(pj))
            mi=sum(pi[s][k] for s in com)/len(com);mj=sum(pj[s][k] for s in com)/len(com)
            cij=sum((pi[s][k]-mi)*(pj[s][k]-mj) for s in com);cii=sum((pi[s][k]-mi)**2 for s in com);cjj=sum((pj[s][k]-mj)**2 for s in com)
            corr.append(cij/math.sqrt(cii*cjj))
    return sum(means)/n,math.sqrt(var+eng)/n,corr
if __name__=='__main__':
    for name,cases,exact in (('EXACT',[(131072,719),(262144,1061),(524288,1579)],True),('MC',[(1048576,2351),(4194304,5153)],False)):
        for k,lab in ((0,'eps_null'),(1,'c_null'),(2,'K_first_null')):
            try:
                m,sd,corr=pooled(cases,exact,k)
                print('%s %s pooled %+.4f +- %.4f (covariance across x included; correlations of the same seed at two x: %s)'%(name,lab,m,sd,' '.join('%.3f'%c for c in corr)))
            except Exception as ex:
                print(name,lab,'not available',ex)

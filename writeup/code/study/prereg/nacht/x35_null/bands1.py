import math,glob,sys
import verdict1 as v
BANDS=v.BANDS;NM=v.NM
def per_seed(x,z,exact):
    rows,w,bse,M=v.engine(x,z,exact,'c1')
    out={}
    for f in glob.glob(f'c1/r_{x}_{z}/s*.txt'):
        e=v.rde(f);s=int(f.split('/s')[-1][:-4]);rec=[]
        for a,b in BANDS:
            E2=sum(e['bin'][i][0] for i in range(a,b));L2=sum(e['bin'][i][4] for i in range(a,b));HL2=sum(e['bin'][i][6] for i in range(a,b))
            d=sum(r['d'] for r in rows[a:b]);t3=sum(r['t3'] for r in rows[a:b]);t4=sum(r['t4'] for r in rows[a:b]);w1=sum(r['w1'] for r in rows[a:b])
            rec.append((-100*(E2-L2+HL2-d-t3-t4)/d,(E2-d-t3-t4)/w1,(L2-HL2)/w1))
        out[s]=rec
    eng=[]
    for i,(a,b) in enumerate(BANDS):
        d=sum(r['d'] for r in rows[a:b]);w1=sum(r['w1'] for r in rows[a:b])
        eng.append((100*bse[i]/d,bse[i]/w1,0.0) if not exact else (0.0,0.0,0.0))
    return out,eng
def pooled(cases,exact,g,k):
    P=[per_seed(x,z,exact) for x,z in cases] if not isinstance(cases[0],tuple) or len(cases[0])==2 else cases
    n=len(P);means=[sum(p[s][g][k] for s in p)/len(p) for p,_ in P];var=0.0
    for i in range(n):
        for j in range(n):
            pi,pj=P[i][0],P[j][0];com=sorted(set(pi)&set(pj))
            mi=sum(pi[s][g][k] for s in com)/len(com);mj=sum(pj[s][g][k] for s in com)/len(com)
            var+=sum((pi[s][g][k]-mi)*(pj[s][g][k]-mj) for s in com)/(len(com)-1)*len(com)/(len(pi)*len(pj))
    eng=sum(p[1][g][k]**2 for p in P)
    return sum(means)/n,math.sqrt(var+eng)/n
if __name__=='__main__':
    out=open('bands_x35_1.txt','w')
    for name,cases,exact in (('EXACT (2^17, 2^18, 2^19)',[(131072,719),(262144,1061),(524288,1579)],True),('MC (2^20, 2^22)',[(1048576,2351),(4194304,5153)],False)):
        P=[per_seed(x,z,exact) for x,z in cases]
        for k,lab in ((0,'eps_null (percent of D)'),(1,'c_null'),(2,'K_first_null(W=2)')):
            line='%-26s %-24s '%(name,lab)+'  '.join('%s %+.3f+-%.3f'%(NM[g],*pooled2) for g in range(5) for pooled2 in [(lambda g=g:(lambda P=P:None))] ) if False else None
            vals=[]
            for g in range(5):
                n=len(P);means=[sum(p[s][g][k] for s in p)/len(p) for p,_ in P];var=0.0
                for i in range(n):
                    for j in range(n):
                        pi,pj=P[i][0],P[j][0];com=sorted(set(pi)&set(pj))
                        mi=sum(pi[s][g][k] for s in com)/len(com);mj=sum(pj[s][g][k] for s in com)/len(com)
                        var+=sum((pi[s][g][k]-mi)*(pj[s][g][k]-mj) for s in com)/(len(com)-1)*len(com)/(len(pi)*len(pj))
                eng=sum(p[1][g][k]**2 for p in P)
                vals.append((sum(means)/n,math.sqrt(var+eng)/n))
            line='%-26s %-24s '%(name,lab)+'  '.join('%s %+.3f +- %.3f'%(NM[g],vals[g][0],vals[g][1]) for g in range(5))
            print(line);out.write(line+'\n')

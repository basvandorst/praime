import json, math
import numpy as np
rows=[]
for fn,lab in (('s1e10.json','1e10'),('s1e12.json','1e12'),('s1e13.json','1e13')):
    d=json.load(open(fn)); R=d['rows']
    N=np.array([r['nfrag'] for r in R],float); S=np.array([r['Stot'] for r in R])
    A=np.array([r['sumB'] for r in R]); V=np.array([r['V'] for r in R])
    sg=np.array([r['sgn_sum'] for r in R]); Nt=N.sum()
    ell=np.mean([r['ellmean'] for r in R])
    Btyp=A.sum()/Nt
    # random-sign null for Stot per Y: sqrt(N)*rms(B); approximate rms(B) by sqrt(sumB2/N) unavailable -> use |B| mean *sqrt(pi/2)
    null=np.sqrt(N.mean())*Btyp*math.sqrt(math.pi/2)
    rows.append(dict(lab=lab,nY=len(R),Nt=Nt,ell=ell,Nf=N.mean(),Btyp=Btyp,
        rmsS=S.std(),null=null,ratio=S.std()/null,
        p=0.5*(1+sg.sum()/Nt),se=math.sqrt(0.25/Nt),
        muV=V.mean(),rel=S.std()/V.mean(),Dphi=np.mean([r['Dphi'] for r in R]),
        agree=np.mean([r['sgn_agree'] for r in R])))
print(f"{'Y':>5} {'nY':>4} {'Nfrag/Y':>8} {'ell':>6} {'|B|typ':>7} {'rms(Stot)':>10} {'null':>7} {'ratio':>6} {'p(+)-0.5':>9} {'z':>5} {'rms/mu':>8} {'D*(phi)':>8} {'agree':>6}")
for r in rows:
    print(f"{r['lab']:>5} {r['nY']:>4} {r['Nf']:>8.1f} {r['ell']:>6.2f} {r['Btyp']:>7.3f} {r['rmsS']:>10.3f} {r['null']:>7.3f} {r['ratio']:>6.3f} {r['p']-0.5:>+9.5f} {(r['p']-0.5)/r['se']:>5.2f} {r['rel']:>8.5f} {r['Dphi']:>8.4f} {r['agree']:>6.4f}")
L=[math.log10(float(r['lab'].replace('1e','1e'))) if False else None for r in rows]
ys=[10,12,13]
import numpy as np
print('\nexponents in Y (log10 fits):')
for key in ('rmsS','Nf','Btyp','ell','rel'):
    v=np.array([r[key] for r in rows]); s=np.polyfit(ys,np.log10(v),1)[0]
    print(f"  {key:7s} ~ Y^{s:+.4f}")
# bias * ell
print('\nbias*ell (the 1/ell law):', [round((r['p']-0.5)*r['ell'],4) for r in rows])

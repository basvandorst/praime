"""Zonder priemgrens 1000: alle oneven semipriemen p<q op volgorde, eerste N; strookbreedte in (b²,a²) en figuur."""
import json, math
def primes(n):
    s=bytearray([1])*(n+1); s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(3,n+1) if s[i]]
LIM=300000; P=primes(LIM//3)
S=sorted((p*q,p,q) for i,p in enumerate(P) for q in P[i+1:] if p*q<=LIM)
print('oneven semipriemen ≤ %d: %d'%(LIM,len(S)))
def band(pts):
    n=len(pts); mx=sum(p[0] for p in pts)/n; my=sum(p[1] for p in pts)/n
    sxx=sum((p[0]-mx)**2 for p in pts); syy=sum((p[1]-my)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
    th=0.5*math.atan2(2*sxy, sxx-syy); c,s=math.cos(th),math.sin(th)
    u=[(p[0]-mx)*c+(p[1]-my)*s for p in pts]; v=[-(p[0]-mx)*s+(p[1]-my)*c for p in pts]
    L=max(u)-min(u); r=abs(sxy)/math.sqrt(sxx*syy); return (max(v)-min(v))/L, r
res=[]
for N in (100,300,1000,3000,10000,30000):
    if N>=len(S): break
    sub=S[:N+1]; M=sub[-1][0]
    pts1=[((q-p)/2,(p+q)/2) for m,p,q in sub]; pts2=[(((q-p)/2)**2,((p+q)/2)**2) for m,p,q in sub]
    w1,r1=band(pts1); w2,r2=band(pts2)
    res.append((N,M,w1,r1,w2,r2)); print('N=%6d M=%7d  (b,a): breedte %.4f |ρ| %.5f   (b²,a²): breedte %.5f |ρ| %.6f   36/M=%.5f'%(N,M,w1,r1,w2,r2,36/M))
json.dump(res,open('results/assen_optim2.json','w'))
# figuur: (b²,a²) met 1000 en 10 000 lijnen (zonder grens), SVG
def svg(N, titel):
    sub=S[:N+1]; M=sub[-1][0]; pts=[(((q-p)/2)**2,((p+q)/2)**2) for m,p,q in sub]
    X1=max(p[0] for p in pts)*1.05; Y1=max(p[1] for p in pts)*1.05
    W,H=520,420; ml,mr,mt,mb=60,10,10,30
    sx=lambda x: ml+x/X1*(W-ml-mr); sy=lambda y: mt+(1-y/Y1)*(H-mt-mb)
    o=[f'<svg viewBox="0 0 {W} {H}" class="pan" role="img" aria-label="{titel}"><rect x="{ml}" y="{mt}" width="{W-ml-mr}" height="{H-mt-mb}" class="veld"/>']
    for i in range(6):
        x=X1*i/5; y=Y1*i/5
        o.append(f'<line x1="{sx(x):.1f}" y1="{mt}" x2="{sx(x):.1f}" y2="{H-mb}" class="lijn"/><text x="{sx(x):.1f}" y="{H-mb+13}" class="as" text-anchor="middle">{x:.2g}</text>')
        o.append(f'<line x1="{ml}" y1="{sy(y):.1f}" x2="{W-mr}" y2="{sy(y):.1f}" class="lijn"/><text x="{ml-4}" y="{sy(y)+4:.1f}" class="as" text-anchor="end">{y:.2g}</text>')
    for c in (15,M):
        xa=0; xb=min(X1,Y1-c); o.append(f'<line x1="{sx(xa):.1f}" y1="{sy(c):.1f}" x2="{sx(xb):.1f}" y2="{sy(xb+c):.1f}" class="ref"/>')
    o.append('<polyline points="'+' '.join(f'{sx(x):.1f},{sy(y):.1f}' for x,y in pts)+'" class="pad"/>')
    o.append(f'<circle cx="{sx(pts[0][0]):.1f}" cy="{sy(pts[0][1]):.1f}" r="4" class="st"/><circle cx="{sx(pts[-1][0]):.1f}" cy="{sy(pts[-1][1]):.1f}" r="4" class="ei"/></svg>')
    return ''.join(o), M
f1,M1=svg(1000,'1000 lijnen'); f2,M2=svg(10000,'10 000 lijnen')
json.dump({'f1000':f1,'M1000':M1,'f10000':f2,'M10000':M2},open('results/assen_optim2_svg.json','w')); print('svg ok',M1,M2)

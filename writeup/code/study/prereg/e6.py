import math,glob
def lsq(xs,ys):
    n=len(xs);mx=sum(xs)/n;my=sum(ys)/n
    b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/sum((x-mx)**2 for x in xs); return b,my-b*mx
for d in ['0','0.001','0.01','0.1']:
    for s in '123':
        pts=[tuple(map(float,l.split())) for l in open(f'e6_{d}_{s}.txt')]
        X=[(math.exp(lx),N) for lx,N in pts]
        # (a) N = c x with c fitted on x in [1e5,1e7] (least squares through origin)
        sel=[(x,N) for x,N in X if x>=1e5]
        c=sum(x*N for x,N in sel)/sum(x*x for x,N in sel)
        # (b) N = c x (ln x)^beta : fit ln(N/x) = ln c + beta ln ln x
        b,a=lsq([math.log(math.log(x)) for x,N in X if x>=1e4],[math.log(N/x) for x,N in X if x>=1e4])
        out=[]
        for model in 'ab':
            rms=[]
            for k in (3,4,5,6):
                E=[(N-(c*x if model=='a' else math.exp(a)*x*math.log(x)**b)) for x,N in X if 10**k<=x<10**(k+1)]
                rms.append(math.sqrt(sum(e*e for e in E)/len(E)))
            th,_=lsq([3,4,5,6],[math.log10(r) for r in rms])
            out.append("theta_%s=%.3f rms@1e6..1e7=%.1f"%(model,th,rms[-1]))
        print("delta=%-6s seed=%s c=%.5f beta=%+.5f  %s"%(d,s,c,b,"  ".join(out)))

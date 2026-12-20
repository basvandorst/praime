import math
def load(fn):
    d={}
    for l in open(fn):
        p=l.split()
        if not p: continue
        if p[0]=='q': d.update(q=int(p[1]),n=int(p[3]),N=int(p[5]),I=int(p[7]))
        if p[0]=='gold': d.update(T3=float(p[8]))
        if p[0]=='HL4sumS4': d.update(HL4=float(p[3]),c=float(p[7]))
        if p[0]=='kirk': d.update(ltwx=float(p[6]),ldiag=float(p[8]),rK=float(p[10]))
        if p[0]=='rows': d.update(sdb=float(p[4]))
    return d
def series(q,ns,sd13=None):
    L=[]
    for n in ns:
        fn=('val_%d_%d.txt' if (q,n) in ((3,13),(5,9)) else 'out_%d_%d.txt')%(q,n)
        d=load(fn); N,I=d['N'],d['I']
        L.append((n,d['rK'],d.get('sdb',sd13),N*d['T3']/d['HL4'],N*I*I/d['HL4']))
    return L
def wfit(L,f):  # r = c - a f(n-tuple), weighted
    w=[1/t[2]**2 for t in L]; xs=[f(t) for t in L]; rs=[t[1] for t in L]
    sw=sum(w); mx=sum(a*b for a,b in zip(w,xs))/sw; mr=sum(a*b for a,b in zip(w,rs))/sw
    sxx=sum(a*(x-mx)**2 for a,x in zip(w,xs)); b=sum(a*(x-mx)*(r-mr) for a,x,r in zip(w,xs,rs))/sxx
    chi=sum(a*(r-mr-b*(x-mx))**2 for a,x,r in zip(w,xs,rs))
    return -b,1/math.sqrt(sxx),mr-b*mx,chi
def prop(L,f):  # r = -phi f, weighted, no constant
    w=[1/t[2]**2 for t in L]; xs=[f(t) for t in L]; rs=[t[1] for t in L]
    phi=-sum(a*x*r for a,x,r in zip(w,xs,rs))/sum(a*x*x for a,x in zip(w,xs))
    chi=sum(a*(r+phi*x)**2 for a,x,r in zip(w,xs,rs)); return phi,1/math.sqrt(sum(a*x*x for a,x in zip(w,xs))),chi
L=series(3,[5,7,9,11,13],0.14)
print("q=3 odd n incl. 13 (sd at 13 assumed 0.14):")
for t in L: print("  n=%2d r_K=%+.3f sd=%.3f x=%.3f  NI^2/HL4=%.2f  r_K/n^2=%+.5f  r_K/(NI^2/HL4)=%+.5f  r_K+x=%+.3f"%(t[0],t[1],t[2],t[3],t[4],t[1]/t[0]**2,t[1]/t[4],t[1]+t[3]))
for name,f in (("x = N T3/HL4",lambda t:t[3]),("n",lambda t:t[0]),("n^2",lambda t:t[0]**2),("N I^2/HL4",lambda t:t[4])):
    a,se,c,chi=wfit(L,f); print("  r = c - a*%-12s a = %.4f +- %.4f  c = %+.3f  chi2 = %.2f (3 dof)"%(name,a,se,c,chi))
for name,f in (("x",lambda t:t[3]),("n",lambda t:t[0]),("n^2",lambda t:t[0]**2),("N I^2/HL4",lambda t:t[4])):
    p,se,chi=prop(L,f); print("  r = -phi*%-12s phi = %.5f +- %.5f  chi2 = %.2f (4 dof)"%(name,p,se,chi))
L4=L[:4]
print("same fits on n = 5..11 only (what was known at registration):")
for name,f in (("x",lambda t:t[3]),("n^2",lambda t:t[0]**2),("N I^2/HL4",lambda t:t[4])):
    a,se,c,chi=wfit(L4,f); p,se2,chi2=prop(L4,f)
    pred=None
    print("  %-10s two-parameter: a=%.4f c=%+.3f chi2=%.2f -> predicts r(13)=%+.3f | proportional: phi=%.5f chi2=%.2f -> predicts r(13)=%+.3f"%(name,a,c,chi,c-a*f(L[4]),p,chi2,-p*f(L[4])))

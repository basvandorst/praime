import math,collections,sys
exec(open('analyse_b.py').read().split('data=collections')[0])
data=collections.defaultdict(dict); nirr={}; cur=None
for line in open('b_raw.txt'):
    w=line.split()
    if w[0]=='n': cur=int(w[1]); nirr[cur]=int(w[3])
    elif w[0]=='T': data[cur][int(w[1])]=int(w[2])
def var(v):
    m=sum(v)/len(v); return m,sum((x-m)**2 for x in v)/(len(v)-1)
V={}; W={}
for n in sorted(data):
    base=I(n)**2/2**n; hs=sorted(data[n])
    w=[(data[n][h]-S(h)*base)/math.sqrt(base) for h in hs]
    W[n]=(w,[S(h) for h in hs]); V[n]=var(w)[1]
def lsq(xs,ys):
    sx=sum(xs)/len(xs); sy=sum(ys)/len(ys)
    b=sum((x-sx)*(y-sy) for x,y in zip(xs,ys))/sum((x-sx)**2 for x in xs); a=sy-b*sx
    r=[y-(a+b*x) for x,y in zip(xs,ys)]
    return a,b,math.sqrt(sum(t*t for t in r)/len(r))
ns=sorted(V); ys=[V[n] for n in ns]
print("model fits for Var(w) over n = 16..32   (structureless model: constant 2)")
m=sum(ys)/len(ys); print(f"  constant      : {m:.3f}                  rms {math.sqrt(sum((y-m)**2 for y in ys)/len(ys)):.4f}")
a,b,r=lsq(ns,ys);        print(f"  a + b n       : {a:+.3f} {b:+.5f} n       rms {r:.4f}   value at n=14: {a+14*b:.3f}")
a2,b2,r2=lsq([math.log(n) for n in ns],ys); print(f"  a + b ln n    : {a2:+.3f} {b2:+.4f} ln n    rms {r2:.4f}")
a3,b3,r3=lsq([2**(-n/2) for n in ns],ys);   print(f"  a + b 2^-n/2  : {a3:+.3f} {b3:+.1f} 2^-n/2  rms {r3:.4f}  (limit {a3:.3f})")
print("\nis the variance independent of S(h)?  corr(w^2, S) per degree, and slope")
for n in ns:
    w,Ss=W[n]; w2=[x*x for x in w]
    mw=sum(w2)/len(w2); mS=sum(Ss)/len(Ss)
    sw=math.sqrt(sum((x-mw)**2 for x in w2)); sS=math.sqrt(sum((x-mS)**2 for x in Ss))
    c=sum((x-mw)*(y-mS) for x,y in zip(w2,Ss))/(sw*sS)
    if n in (16,20,24,28,32) or n==ns[-1]: print(f"  n={n:>2}  corr(w^2,S) = {c:+.4f}   (1/sqrt(1023) = {1/math.sqrt(1023):.4f})")
cs=[]
for n in ns:
    w,Ss=W[n]; w2=[x*x for x in w]
    mw=sum(w2)/len(w2); mS=sum(Ss)/len(Ss)
    sw=math.sqrt(sum((x-mw)**2 for x in w2)); sS=math.sqrt(sum((x-mS)**2 for x in Ss))
    cs.append(sum((x-mw)*(y-mS) for x,y in zip(w2,Ss))/(sw*sS))
print(f"  mean over the 17 degrees: {sum(cs)/len(cs):+.4f}")
print("\nby contrast, corr(z^2, S) where z = w/sqrt(S) (the Poisson normalisation):")
cs=[]
for n in ns:
    w,Ss=W[n]; z2=[(x*x)/s for x,s in zip(w,Ss)]
    mw=sum(z2)/len(z2); mS=sum(Ss)/len(Ss)
    sw=math.sqrt(sum((x-mw)**2 for x in z2)); sS=math.sqrt(sum((x-mS)**2 for x in Ss))
    cs.append(sum((x-mw)*(y-mS) for x,y in zip(z2,Ss))/(sw*sS))
print(f"  mean over the 17 degrees: {sum(cs)/len(cs):+.4f}")

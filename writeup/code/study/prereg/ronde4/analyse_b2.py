import math, sys, collections
exec(open('analyse_b.py').read().split('data=collections')[0])

data=collections.defaultdict(dict); nirr={}; cur=None
for line in open(sys.argv[1] if len(sys.argv)>1 else 'b_raw.txt'):
    w=line.split()
    if len(w)<3: continue
    if w[0]=='n': cur=int(w[1]); nirr[cur]=int(w[3])
    elif w[0]=='T':
        try: data[cur][int(w[1])]=int(w[2])
        except ValueError: pass

def sd(v):
    m=sum(v)/len(v); return m, math.sqrt(sum((x-m)**2 for x in v)/(len(v)-1))

print("w = (A - M) / sqrt(I(n)^2/2^n): residual in units of the STRUCTURELESS model")
print("structureless pair model predicts sd(w) = sqrt(2) = 1.4142 for every n and every shift\n")
print(f"{'n':>3} {'shifts':>6} {'sd(w)':>7} {'sd(w)^2':>8} {'mean w':>8} {'sd(z)':>7} {'pred sqrt(2/S)':>14}")
tab=[]
for n in sorted(data):
    hs=sorted(data[n])
    if len(hs)<50: continue
    if nirr[n]!=I(n): print(f"{n}: irreducible count mismatch, skipped"); continue
    base=I(n)**2/2**n
    W=[]; Zs=[]; Ss=[]
    for h in hs:
        A=data[n][h]; s=S(h); M=s*base
        W.append((A-M)/math.sqrt(base)); Zs.append((A-M)/math.sqrt(M)); Ss.append(s)
    mw,sw=sd(W); mz,sz=sd(Zs)
    predz=sum(math.sqrt(2/s) for s in Ss)/len(Ss)
    print(f"{n:>3} {len(hs):>6} {sw:>7.4f} {sw*sw:>8.4f} {mw:>8.3f} {sz:>7.4f} {predz:>14.4f}")
    tab.append((n,sw*sw,len(hs)))

print("\nlinear fit sd(w)^2 = a + b n over the full-grid degrees:")
pts=[(n,v) for n,v,k in tab if k>900]
sx=sum(p[0] for p in pts)/len(pts); sy=sum(p[1] for p in pts)/len(pts)
b=sum((p[0]-sx)*(p[1]-sy) for p in pts)/sum((p[0]-sx)**2 for p in pts)
a=sy-b*sx
print(f"  a = {a:.4f}   b = {b:.5f}    (structureless model: a = 2, b = 0)")
res=[v-(a+b*n) for n,v in pts]
print(f"  residual rms {math.sqrt(sum(x*x for x in res)/len(res)):.4f}  over n = {pts[0][0]}..{pts[-1][0]}")

print("\nsd(w) per singular-series group (does the fluctuation know about S?):")
for n in sorted(data):
    hs=sorted(data[n])
    if len(hs)<900 or n<26: continue
    base=I(n)**2/2**n
    g=collections.defaultdict(list)
    for h in hs:
        s=S(h); A=data[n][h]
        g[round(s,4)].append((A-s*base)/math.sqrt(base))
    print(f"  n={n}")
    for s in sorted(g):
        if len(g[s])<25: continue
        m,v=sd(g[s])
        print(f"    S={s:<7.4f} shifts {len(g[s]):>4}  sd(w) {v:.4f}  mean(w) {m:+.3f}  sd(z)=sd(w)/sqrt(S) {v/math.sqrt(s):.4f}")

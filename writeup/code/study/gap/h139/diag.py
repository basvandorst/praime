import numpy as np, sys
exec(open('kstar_scan.py').read().split('t0 = time.time()')[0])
bp = float(sys.argv[4])
a, k = a_and_kstar(np.array([bp])); a=a[0]; k=k[0]
print("beta'", bp, "a", a, "1-a", 1-a, "k*", k, "g13", gamma**(-1/3))
def hull_edges(alpha):
    h = np.floor(alpha - ks*bp + ks**2*gamma).astype(int)
    pts=list(zip(ks.tolist(), h.tolist()))
    H=[]
    for p in pts:
        while len(H)>=2 and (H[-1][0]-H[-2][0])*(p[1]-H[-2][1])-(H[-1][1]-H[-2][1])*(p[0]-H[-2][0])<=0: H.pop()
        H.append(p)
    return H, h
for al in [a-1e-9, a+1e-9]:
    H,h = hull_edges(al)
    xs=[p[0] for p in H]
    near=[p for p in H if abs(p[0])<=3*abs(k)+5]
    print("alpha",round(al,9),"vertices near 0:",near)
    # fractional parts eps_k near 0
    eps = np.mod(al - ks*bp + ks**2*gamma, 1.0)
    sel = np.abs(ks)<=abs(k)+2
    print(" eps_k for |k|<=k*+2:", " ".join(f"{int(kk)}:{e:.3f}" for kk,e in zip(ks[sel],eps[sel]) if abs(kk)%max(1,abs(k)//6)==0 or abs(abs(kk)-abs(k))<=1))

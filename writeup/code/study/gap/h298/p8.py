import numpy as np, math
# weight as the project defines it: G(j,k) = sum_{x<=l(k)} e(-m j x / k), l(k)=0.88 Y^{1/3}/k (sec.284)
def G(m,j,k,l):
    if k==0: return 0j
    x=np.arange(1,l+1,dtype=np.float64)
    return np.exp(-2j*np.pi*m*j*x/k).sum()
print("%-7s %-5s %-5s | %-9s %-9s %-8s %-8s %s"%("Y","K0","j","max|w|","TV_k(w)","TV/max","TV/logK","TV/K"))
rows=[]
for Y in (10**8,10**10,10**12):
    K0=int(1.1447*Y**(1.0/6)); k1=max(2,int(0.44*(Y**(1.0/6))**0.5))
    Ycr=0.88*Y**(1.0/3)
    for jf in (0.5,0.9):
        j=max(1,int(jf*K0))
        ks=[k for k in range(max(k1,j+1),K0+1)]
        if len(ks)<4: continue
        ws=[]
        for k in ks:
            l=max(1,int(round(Ycr/k)))
            ws.append(G(1,j,k,l))
        ws=np.array(ws)
        tv=np.abs(np.diff(ws)).sum(); mx=np.abs(ws).max()
        rows.append((Y,K0,j,mx,tv,tv/mx,tv/math.log(K0),tv/K0))
        print("%-7s %-5d %-5d | %-9.3f %-9.3f %-8.3f %-8.3f %.4f"%('1e%d'%round(math.log10(Y)),K0,j,mx,tv,tv/mx,tv/math.log(K0),tv/K0))
print()
print("P8 falsifier: TV/log(K0) bounded by 10 and NOT growing across scales.")
for jf,lab in ((0.5,'j=0.5K0'),(0.9,'j=0.9K0')):
    v=[r[6] for r in rows if abs(r[2]-int(jf*r[1]))<=1]
    print("  %s: TV/logK0 =",lab,[round(x,3) for x in v])

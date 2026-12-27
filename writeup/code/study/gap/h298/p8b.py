import numpy as np, math
def Gk(m,j,k,l):
    x=np.arange(1,l+1,dtype=np.float64)
    return np.exp(-2j*np.pi*m*j*x/k).sum()
print("%-6s %-5s %-5s | %-8s %-8s %-8s | %-9s %-9s %-10s %s"%(
      "Y","K0","j","max|w|","mean|w|","med|w|","TV/max","TV/mean","TV/(max logK)","TV/(mean logK)"))
res={}
for Y in (10**8,10**10,10**12):
    K0=int(1.1447*Y**(1.0/6)); k1=max(2,int(0.44*(Y**(1.0/6))**0.5)); Ycr=0.88*Y**(1.0/3)
    for jf in (0.3,0.5,0.9):
        j=max(1,int(jf*K0))
        ks=[k for k in range(max(k1,j+1),K0+1)]
        if len(ks)<4: continue
        ws=np.array([Gk(1,j,k,max(1,int(round(Ycr/k)))) for k in ks])
        a=np.abs(ws); tv=np.abs(np.diff(ws)).sum(); L=math.log(K0)
        print("%-6s %-5d %-5d | %-8.3f %-8.3f %-8.3f | %-9.3f %-9.3f %-10.4f %.4f"%(
            '1e%d'%round(math.log10(Y)),K0,j,a.max(),a.mean(),np.median(a),
            tv/a.max(),tv/a.mean(),tv/(a.max()*L),tv/(a.mean()*L)))
        res.setdefault(jf,[]).append((K0,tv/a.mean(),tv/(a.mean()*L)))
print("\nIs TV/mean|w| ~ log K (bounded ratio) or ~ K (growing)?")
for jf,v in res.items():
    print("  j=%.1fK0:  TV/mean = %s   TV/(mean logK) = %s"%(jf,[round(x[1],2) for x in v],[round(x[2],3) for x in v]))
    if len(v)>=3:
        import math as M
        e=M.log(v[-1][1]/v[0][1])/M.log(v[-1][0]/v[0][0])
        print("          exponent of TV/mean in K0: %.3f  (0 = bounded, 1 = factor k)"%e)

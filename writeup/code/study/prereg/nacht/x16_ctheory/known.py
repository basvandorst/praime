import math,os,sys
G=0.5772156649015329;L2P=math.log(2*math.pi)
B_HALF=(G+L2P)/2
X5='/home/bas/tien-experimenten/nacht/x5_cdecay/';X14='/home/bas/tien-experimenten/nacht/x14_c3more/';X1='/home/bas/tien-experimenten/nacht/x1_integers/'
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    return d
def efile(x):
    e=int(round(math.log2(x)))
    c=[]
    if 2**e==x:c+=[X1+f'train/e{e}.txt',X1+f'blind/e{e}.txt']
    c+=[X1+f'blind2/e{x}.txt',X5+f'data/e{x}.txt',X14+f'data/e{x}.txt']
    for p in c:
        if os.path.exists(p):return p
def hfile(x):
    for p in (X5+f'hl/hl{x}.txt',X14+f'hl/hl{x}.txt',f'hl/hl{x}.txt'):
        if os.path.exists(p):return p
ZEROS=[14.134725142,21.022039639,25.010857580,30.424876126,32.935061588,37.586178159,40.918719012,43.327073281,48.005150881,49.773832478,52.970321478,56.446247697,59.347044003,60.831778525,65.112544048,67.079810529,69.546401711,72.067157674,75.704690699,77.144840069,79.337375020,82.910380854,84.735492981,87.425274613,88.809111208,92.491899271,94.651344041,95.870634228,98.831194218,101.317851006]
BZ=2+G-math.log(4*math.pi)
def c_zeta(n=4000):
    cross=0.0
    for g in ZEROS:
        r=complex(0.5,g);w=2/abs(r)**2
        s=0.0
        for i in range(n):
            t=(i+0.5)/n;a=(1-t)**r;b=-(t**r)
            s+=2*a.real+2*b.real+2*(a*b.conjugate()).real
        cross+=w*s/n
    return 2*BZ+cross,2*BZ,cross
def c_bulk(h,x):
    eps=B_HALF*x/h['sumSW']
    return 2*eps*h['sumS2W2']/h['sumS2W']
def rows():
    xs=[2**e for e in range(16,26)]+[10**7,2*10**7,3*10**7,2**26,10**8,2**27,2**28,340000000,430000000,536870912]
    out=[]
    for x in xs:
        e=rd(efile(x));h=rd(hfile(x));D=e['diag']
        t3=h['n3x2_hl']/D;t4=h['d4_est']/D;w1=2*h['sumS2W']/D;se=h['d4_se']/D
        m0=1+t3+t4;k=e['kappa'];c=(k-m0)/w1
        sig=math.sqrt(0.0045**2+se**2+(6.5/math.sqrt(x))**2)
        out.append(dict(x=x,k=k,t3=t3,t4=t4,se=se,w1=w1,m0=m0,c=c,sig=sig,sc=sig/w1,cb=c_bulk(h,x),h=h,e=e))
    return out
if __name__=='__main__':
    cz,cd,cc=c_zeta()
    print(f"b=(gamma+log2pi)/2={B_HALF:.6f}  8b/3={8*B_HALF/3:.6f}  c_zeta={cz:.4f} (diag {cd:.4f} cross30 {cc:+.4f})")
    R=rows()
    for r in R:
        x=r['x'];h=r['h'];e=r['e']
        ms=x*x/2-0.5*x*math.log(x)+0.5*(1-G-L2P)*x
        po=e['psi_odd']-x
        sr=(e['sumE']/x-po)
        print(f"{x:>10d} L={math.log(x):5.2f} c_meas={r['c']:6.3f}+-{r['sc']:.3f} c_bulk={r['cb']:.4f} pull(bulk+z)={(r['c']-r['cb']-cz)/r['sc']:+5.2f}  sumSW/MS-1={h['sumSW']/ms-1:+.2e} sumE/x-dpsi={sr:.4f} S2W2/(x S2W)={h['sumS2W2']/h['sumS2W']/x:.5f}")
    for lo in (0,13,10):
        sel=R[lo:]
        w=[1/r['sc']**2 for r in sel];cw=sum(a*r['c'] for a,r in zip(w,sel))/sum(w);s=1/math.sqrt(sum(w))
        chi=sum(((r['c']-r['cb']-cz)/r['sc'])**2 for r in sel);chi3=sum(((r['c']-3)/r['sc'])**2 for r in sel);chib=sum(((r['c']-r['cb'])/r['sc'])**2 for r in sel)
        print(f"from index {lo} (n={len(sel)}): weighted c={cw:.3f}+-{s:.3f}; chi2 bulk+zeta={chi:.2f} bulk only={chib:.2f} c=3: {chi3:.2f}")

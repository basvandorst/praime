import mpmath as mp
mp.mp.dps=30
def Psi(p): return mp.cos(2*mp.pi*(p*p-p-mp.mpf(1)/16))/mp.cos(2*mp.pi*p)
def C(k,p):
    d=lambda n: mp.diff(Psi,p,n)
    if k==0: return Psi(p)
    if k==1: return -d(3)/(96*mp.pi**2)
    if k==2: return d(2)/(64*mp.pi**2)+d(6)/(18432*mp.pi**4)
C0s=[0.38268343236508977173,0.43724046807752044936,0.13237657548034352332,-0.01360502604767418865,-0.01356762197010358089,-0.00162372532314446528,0.00029705353733379691,0.00007943300879521470,0.00000046556124614505,-0.00000143272516309551,-0.00000010354847112313,0.00000001235792708386,0.00000000178810838580,-0.00000000003391414390]
C1s=[-0.02682510262837534703,0.01378477342635185305,0.03849125048223508223,0.00987106629906207647,-0.00331075976085840433,-0.00146478085779541508,-0.00001320794062487696,0.00005922748701847141,0.00000598024258537345,-0.00000096413224561698,-0.00000018334733722714,0.00000000446708756272,0.00000000270963508218,0.00000000007785288654]
def ser(cs,z,odd):
    return sum(c*z**(2*i+(1 if odd else 0)) for i,c in enumerate(cs))
for p in [0.1,0.3,0.45,0.7,0.9]:
    z=1-2*p
    print(p,'C0',mp.nstr(C(0,p),12),ser(C0s,z,False),' C1',mp.nstr(C(1,p),12),ser(C1s,z,True),ser(C1s,-z,True),' C2',mp.nstr(C(2,p),10))
def Zmain(t,terms):
    t=mp.mpf(t);a=mp.sqrt(t/(2*mp.pi));m=int(mp.floor(a));th=mp.siegeltheta(t);p=a-m
    s=2*sum(mp.cos(th-t*mp.log(n))/mp.sqrt(n) for n in range(1,m+1))
    sg=1 if m%2 else -1
    r=C(0,p)
    if terms>=2: r+=C(1,p)/a
    if terms>=3: r+=C(2,p)/a**2
    return s+sg*r/mp.sqrt(a)
for t in [236.524229665816206,1419.42248094599569,9877.78265400550114,300.3]:
    ex=mp.siegelz(t)
    print(t,'exact',mp.nstr(ex,8),' err C0 %.2e C0+C1 %.2e C0+C1+C2 %.2e'%tuple(float(abs(Zmain(t,k)-ex)) for k in (1,2,3)))

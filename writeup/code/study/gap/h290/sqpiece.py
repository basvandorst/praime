import math
# At x0 = sqrt(Y) exactly (Y a perfect square): N_t = x0^2(x0^2 - x0 t + t^2), and
# x0^2 - x0 t + t^2 = t^2 (mod x0), so r_t = N_t mod x0^3 = x0^2 * (t^2 mod x0).
# Then r_t depends on t only through t^2 mod x0: S is symmetric under t -> x0 - t, so the
# near-integer residues are hit TWICE and |S| is about double the generic value.
bad=0; tot=0
for Y in (10**8,10**10,10**12,4*10**10,(1234567)**2):
    x0=math.isqrt(Y)
    if x0*x0!=Y: continue
    D=x0**3; l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7)))
    for t in range(min(ell,3000)):
        tot+=1
        if (Y*(x0*x0-x0*t+t*t))%D != (x0*x0)*((t*t)%x0): bad+=1
    M=max(2,round(math.sqrt(ell)))
    S=[t for t in range(ell) if M*((x0*x0)*((t*t)%x0))<D or M*(D-(x0*x0)*((t*t)%x0))<D]
    # distinct residues t^2 mod x0 among S, versus |S|
    res=len(set((t*t)%x0 for t in S))
    print("Y=%-14d x0=%-8d ell=%5d M=%3d  |S|=%4d  rho=%.3f  distinct t^2 mod x0 in S=%4d  ratio=%.2f"
          %(Y,x0,ell,M,len(S),len(S)*M/(2.0*ell),res,len(S)/max(res,1)))
print("identity r_t = x0^2 (t^2 mod x0):  %d failures of %d" % (bad,tot))
# and a NON-square Y of the same size, same band position, for contrast
for Y in (10**12+1, 999999999989):
    x0=math.isqrt(Y); D=x0**3; l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    S=[t for t in range(ell) if M*((Y*(x0*x0-x0*t+t*t))%D)<D or M*(D-(Y*(x0*x0-x0*t+t*t))%D)<D]
    print("non-square Y=%-14d x0=%-8d ell=%5d |S|=%4d rho=%.3f"%(Y,x0,ell,len(S),len(S)*M/(2.0*ell)))

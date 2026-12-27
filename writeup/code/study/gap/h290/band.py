# Hypothesis: rho is elevated where the quasi-rotation step {Y/x0^2} is near 0 or 1 (section 316),
# which happens at the BOTTOM of the band, x0 ~ sqrt(Y), where Y/x0^2 ~ 1.
import math
Y=10**12; A=math.isqrt(Y)
print(" x0/sqrt(Y)   Y/x0^2   frac    ell    M   |S|   rho")
for mult in (1.0,1.0005,1.002,1.01,1.05,1.1,1.2,1.4,1.7,2.0,2.5,3.0):
    x0=int(A*mult); D=x0**3
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    nS=0
    for t in range(ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D or M*(D-r)<D: nS+=1
    s=Y/x0**2
    print("  %6.4f   %8.5f  %.4f  %5d %4d %5d  %.3f"%(mult,s,s%1.0,ell,M,nS,nS*M/(2.0*ell)))

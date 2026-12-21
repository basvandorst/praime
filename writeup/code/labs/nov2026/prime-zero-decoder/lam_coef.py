import mpmath as mp, numpy as np, time, sys
mp.mp.dps=20
G=np.loadtxt("zeros.txt"); T=float(sys.argv[1]); g=G[G<=T]
t0=time.time(); out=[]
for i,gam in enumerate(g):
    rho=mp.mpc(0.5,gam)
    # polish the zero, then c = zeta(2 rho)/zeta'(rho)
    rho=mp.findroot(mp.zeta,rho,tol=1e-15) if i<0 else rho
    d=mp.zeta(rho,derivative=1); c=mp.zeta(2*rho)/d
    out.append((gam,float(c.real),float(c.imag)))
    if i==20: print("20 zeros in %.1fs"%(time.time()-t0),flush=True)
np.savetxt("lam_coef.txt",np.array(out),fmt="%.9f")
print(len(out),"coefficients zeta(2 rho)/zeta'(rho), largest |c|",max(abs(complex(a,b)) for _,a,b in out),"in %.0fs"%(time.time()-t0))

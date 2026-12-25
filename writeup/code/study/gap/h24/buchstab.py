import math, sys
# Buchstab omega: omega(u)=1/u (1<=u<=2), (u omega(u))' = omega(u-1) for u>2; grid integration
N=20000; U=12.0; du=U/N
u=[1+i*du for i in range(N+1)]
w=[0.0]*(N+1)
for i in range(N+1):
    if u[i]<=2: w[i]=1/u[i]
def om(x):
    if x<1: return 0.0
    i=int((x-1)/du); i=min(i,N-1); t=(x-1)/du-i
    return w[i]*(1-t)+w[i+1]*t
# integrate (u w)' = w(u-1) with trapezoid
for i in range(1,N+1):
    if u[i]<=2: continue
    f0=om(u[i-1]-1); f1=om(u[i]-1)
    w[i]=(u[i-1]*w[i-1]+0.5*du*(f0+f1))/u[i]
def omega(x): return om(x)
if __name__=="__main__":
    for z in (31,211,1000,10000):
        for x in (1e12,1e14):
            uu=math.log(x)/math.log(z)
            sz=1.0
            for p in range(2,z+1):
                if all(p%q for q in range(2,int(p**0.5)+1)): sz*=1-1/p
            dens_b=omega(uu)/math.log(z)
            print(f"z={z} x={x:.0e} u={uu:.2f} omega={omega(uu):.4f} dens_buchstab={dens_b:.4f} s_z={sz:.4f} Q=u*omega={uu*omega(uu):.2f} Q=lnx*s_z={math.log(x)*sz:.2f}")

import math, json
# Mechanism: at x0 = floor(sqrt Y) the leading term of r_t/D is ((t^2 + c) mod x0)/x0 with
# c = Y - x0^2.  When c = o(x0), every t with t^2 < x0/M has t^2 mod x0 = t^2 < x0/M and so
# lies in S_- AUTOMATICALLY.  That is an extra sqrt(x0/M) elements on top of the generic 2l/M,
# so  rho ~ 1 + sqrt(x0*M)/(2l),  which at x0 = sqrt(Y), l = Y^(2/7), M = sqrt(l) is
# 1 + Y^(1/28)/2 -- unbounded.
rows=[]
for Y in (10**8,10**10,10**12,10**14,10**16,10**18):
    x0=math.isqrt(Y); D=x0**3; c=Y-x0*x0
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    auto=sum(1 for t in range(ell) if t*t < x0/M)          # predicted automatic members
    nm=0; nS=0
    for t in range(ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: nm+=1; nS+=1
        elif M*(D-r)<D: nS+=1
    gen=2*ell/M
    pred=1+math.sqrt(x0*M)/(2*ell)
    rows.append(dict(Y=Y,c=c,ell=ell,M=M,auto=auto,nm=nm,nS=nS,rho=nS*M/(2.0*ell),pred=pred))
    print("Y=%-20d c=%d  ell=%6d M=%4d  auto=%4d (sqrt(x0/M)=%6.1f)  |S_-|=%5d  |S|=%5d  rho=%.3f  predicted rho=%.3f"
          %(Y,c,ell,M,auto,math.sqrt(x0/M),nm,nS,nS*M/(2.0*ell),pred))
print()
print("auto/|S_-| ratio:", ["%.3f"%(r["auto"]/r["nm"]) for r in rows])
print("rho / (1 + Y^(1/28)/2):", ["%.3f"%(r["rho"]/(1+Y**(1/28)/2)) for r,Y in zip(rows,(10**8,10**10,10**12,10**14,10**16,10**18))])
json.dump(rows,open("mech.json","w"),indent=1)

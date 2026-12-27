import math, json
from sympy import nextprime
# Is the null sqrt(n/12) right?  Compare the EMPIRICAL variance of u to 1/12, and rebuild the
# ratio with the empirical variance.  If Var(u) << 1/12 the factor 2 is a wrong null, not cancellation.
def run(x0,c=1):
    Y=x0*x0+c; D=x0**3
    l1=round((x0**4/Y)**(1/3)); ell=max(4,round(l1**(6/7))); M=max(2,round(math.sqrt(ell)))
    T=math.isqrt(x0//M)+1; um=[]
    for t in range(min(T,ell),ell):
        r=(Y*(x0*x0-x0*t+t*t))%D
        if M*r<D: um.append((r*M)/D)
    n=len(um); mean=sum(um)/n; var=sum((u-mean)**2 for u in um)/(n-1)
    cs=sum(u-0.5 for u in um)
    return dict(x0=x0,n=n,mean=mean,var=var,var_ratio=var/(1/12),
                Q_uniform=abs(cs)/math.sqrt(n/12), Q_empirical=abs(cs)/math.sqrt(n*var))
print(" x0            n   mean(u)  Var(u)   Var/(1/12)   Q(uniform null)  Q(empirical null)")
rows=[]
for size in (10**6,10**7,10**8):
    for lab,x0 in (("10^k",size),("prime",int(nextprime(size))),("2p",2*int(nextprime(size//2)))):
        r=run(x0); rows.append(r)
        print("%-11d %4d  %.4f  %.5f   %.3f        %.3f            %.3f"
              %(x0,r["n"],r["mean"],r["var"],r["var_ratio"],r["Q_uniform"],r["Q_empirical"]))
import statistics as st
print()
print("median Var/(1/12) = %.3f    median Q(uniform) = %.3f    median Q(empirical) = %.3f"
      %(st.median([r["var_ratio"] for r in rows]),st.median([r["Q_uniform"] for r in rows]),
        st.median([r["Q_empirical"] for r in rows])))
json.dump(rows,open("null.json","w"),indent=1)

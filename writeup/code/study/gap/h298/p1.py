import sympy as sp
k,Y,n,j,m=sp.symbols('k Y n j m',positive=True)
f=2*m*sp.sqrt(Y*(n*k+j)/k)
print("f =",f)
for r in range(1,5):
    d=sp.simplify(sp.diff(f,k,r))
    # leading behaviour for j/(nk) small
    lead=sp.simplify(sp.limit(d*k**(r+1)/(m*j*sp.sqrt(Y/n)),k,sp.oo))
    print("r=%d  f^(r)*k^(r+1)/(m j sqrt(Y/n)) -> %s"%(r,sp.nsimplify(lead)))

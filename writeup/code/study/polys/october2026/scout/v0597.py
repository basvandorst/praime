from sympy import factorint
def om(v):
    return sum(factorint(v).values())
def cps(f,N):
    return sum(1 for x in range(N+1) if (v:=f(x))>1 and om(v)<=2)
N=10000
polys={
 'x^2+x+247757':lambda x:x*x+x+247757,
 'x^2+x+41 shifted c=5000':lambda x:(x-5000)**2+(x-5000)+41,
 'x^2+x+247757 shifted 5000':lambda x:(x-5000)**2+(x-5000)+247757,
 'x^2+x+21377 shifted 5000':lambda x:(x-5000)**2+(x-5000)+21377,
 'x^2+x+72491 shifted 5000':lambda x:(x-5000)**2+(x-5000)+72491,
 '2x^2+2x+67387 shifted 5000':lambda x:2*(x-5000)**2+2*(x-5000)+67387,
}
for k,f in polys.items(): print(k,cps(f,N))
g=lambda x:x*x-9999*x+25242757
print('expanded 0..10000',cps(g,10000),'0..9999',cps(g,9999),'distinct values',len({g(x) for x in range(10001)}),'max',g(0))

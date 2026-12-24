import numpy as np, math
def usp(G, ns, NG):
    th=(np.arange(NG)+0.5)*math.pi/NG; gr=np.meshgrid(*([th]*G), indexing='ij'); dens=np.ones_like(gr[0])
    for i in range(G):
        dens=dens*np.sin(gr[i])**2
        for j in range(i+1,G): dens=dens*(np.cos(gr[i])-np.cos(gr[j]))**2
    dens/=dens.sum()
    return {n: ((sum(2*np.cos(n*g) for g in gr))**2*dens).sum() for n in ns}
for G,NG in ((1,4000),(2,600),(3,120),(4,48)):
    m=usp(G, range(1,2*G+6), NG); print('USp(%d): E[(tr U^n)^2] for n=1..%d:' % (2*G, 2*G+5), ' '.join('%d:%.3f'%(n,v) for n,v in m.items()))

import tab, base4, modelZ as M, zpred
npr={}
def nprim_counts(n):
    pass
for n in range(10,17):
    d=tab.parse(f'small/dec_{n}.txt'); g=base4.ing(f'small/ing_{n}.txt')[n]; T=n//2-1
    lin=sum(d['deg'][D][1] for D in d['deg'] if D<=T)
    print(n, 'kappa %.5f lin %.5f'%(g['kappa'],lin), 'B4+d3N %.5f'%(M.k4(n,g['sumS2'],2.0)+M.d3N(n,g['sumS2'])), 'resid*n2 %.1f'%((g['kappa']-M.k4(n,g['sumS2'],2.0)-M.d3N(n,g['sumS2']))*n*n))

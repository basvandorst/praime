import mpmath,time,sys,numpy as np,random
mpmath.mp.dps=20
new=np.fromfile(sys.argv[1],dtype=np.float64)
old=np.fromfile(sys.argv[2],dtype=np.float64) if len(sys.argv)>2 else None
print('zeros',len(new),'last',new[-1])
random.seed(5)
idx=sorted(set([31,32,50,100,150,200,300,500,700,1000,1500,2000,3000,5000,7000,10000,20000,50000,100000,300000,1000000,1999999,2000000]+[random.randint(31,400000) for _ in range(40)]+[random.randint(400000,2000000) for _ in range(15)]))
worst=0;wo=0;t=time.time()
for n in idx:
    z=float(mpmath.zetazero(n).imag);e=abs(z-new[n-1]);worst=max(worst,e)
    if old is not None and n<=len(old):wo=max(wo,abs(z-old[n-1]))
    if e>1e-7:print('n',n,'err %.2e'%e)
print('checked',len(idx),'zeros: max error new %.2e'%worst,('old %.2e'%wo) if old is not None else '','%.0fs'%(time.time()-t))

import time, numpy as np, e2lib
t=time.time(); S=e2lib.setup(11,8); print('setup',time.time()-t, 'N',S['N'])
F=S['F']; print('sum',F.sum(),'nonzero frac',(F>0).mean(),'values',np.unique(F)[:8])
hat=S['C']@F; print('max |hat| nontrivial',np.abs(hat[1:]).max(),'Weil',(S['m']-1)*2**5.5, 'imag err',np.abs(hat-np.conj(hat[S['conj']])).max())
rng=np.random.default_rng(1)
for f in (0.3,0.6,0.9):
    Q=e2lib.randomQ(S,f,rng); t=time.time(); b=e2lib.bounds(S,Q,[int(np.argmin(F)),int(np.argmax(F))]); print(f,Q.mean(),b,[F[int(np.argmin(F))],F[int(np.argmax(F))]],time.time()-t)

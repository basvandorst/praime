import array,math,sys
from lib import *
from pgl import G,act,fixed_space,span
for n in (23,24,25,26):
    a=array.array('h'); a.frombytes(open(f'zt/Cz_{n}.bin','rb').read())
    fixed=set()
    for nm,g in G.items(): fixed|=span(fixed_space(n,g))
    thr4=4*4096; c4=0; c4f=0; mx=0; mxf=0
    for i in range(1,len(a)):
        v=abs(a[i])
        if v>thr4:
            if i in fixed: c4f+=1
            else: c4+=1
        if v>mx and i not in fixed: mx=v
    K=len(a)-1-len(fixed-{0})
    e4=K*math.erfc(4/math.sqrt(2))
    print(f'n={n} trivial-stabilizer h: max|z|={mx/4096:.3f} bound={math.sqrt(2*n*math.log(2))+1:.3f} | |z|>4: {c4} exp {e4:.1f} ratio {c4/e4:.3f} | fixed h with |z|>4: {c4f} of {len(fixed)-1}')

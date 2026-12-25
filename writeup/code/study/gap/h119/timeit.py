import time, sys
sys.argv=['x','1000000000','1']
exec(open('tails.py').read().split('Y0 = int')[0])
for Y in (10**8, 10**9, 10**10):
    t=time.time(); v=hull_V(Y); print(Y, v, round(time.time()-t,3))

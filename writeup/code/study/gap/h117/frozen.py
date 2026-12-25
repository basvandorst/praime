import math, json
from extremes import hull_pts
def issq(n): r=math.isqrt(n); return r*r==n
res={}
for Y in (10**8, 10**8+7, 10**8-7, 10**8+1, 99980001, 99980001+5, 10**10, 10**10+7):
    H=hull_pts(Y); sq=0; tot=0; sqdirs=set()
    for (x1,y1),(x2,y2) in zip(H[:-1],H[1:]):
        dx,dy=x2-x1,y1-y2; g=math.gcd(dx,dy); q,p=dx//g,dy//g; tot+=1
        if issq(q*p): sq+=1; sqdirs.add((q,p))
    res[Y]=dict(V=len(H), edges_with_qp_square=sq, distinct=len(sqdirs))
    print(Y, res[Y])
json.dump({str(k):v for k,v in res.items()}, open('frozen.json','w'))

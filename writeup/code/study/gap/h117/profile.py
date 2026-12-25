import numpy as np, json, math
from extremes import V
out={}
for m,R,step in ((10000,600,2),(100000,900,6)):
    Y0=m*m; js=list(range(-R,R+1,step)); Vs=np.array([V(Y0+j) for j in js],float)
    T=Y0**(1/6); base=np.median(np.concatenate([Vs[:len(js)//6],Vs[-len(js)//6:]]))
    prof=Vs-base
    # dip: width at half depth around j=0
    d0=prof[len(js)//2]; half=[j for j,p in zip(js,prof) if p<=d0/2]
    out[str(m)]=dict(T=T, depth_at_0=float(d0), depth_over_T=float(d0/T), base=float(base), halfwidth_range=[min(half),max(half)] if half else None, Y13=Y0**(1/3), prof_j=js, prof=prof.tolist())
    print(m, 'T=%.1f depth %.0f (%.2f T) base %.0f half-depth j-range'%(T,d0,d0/T,base), out[str(m)]['halfwidth_range'], 'Y^(1/3)=%.0f'%Y0**(1/3))
    # print coarse profile
    for j,p in zip(js[::max(1,len(js)//20)],prof[::max(1,len(js)//20)]): print('   j=%6d  dV=%+.0f'%(j,p))
json.dump(out, open('profile.json','w'))

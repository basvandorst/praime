import cmath, math, random, sys, json
from chars import Lzeros
random.seed(7)
def setup(M):
    D,G,ix,mul,ords,chars,val,out=Lzeros(M); g=len(G)
    r2=[0]*g
    for i in range(g): r2[mul[i][i]]+=1
    zs=[(ch,a/2**.5) for ch,al in out if not all(x==0 for x in ch) for a in al if abs(abs(a)-2**.5)<1e-8]
    return G,val,r2,zs
def coef(G,val,zs,i,j):
    g=len(G); C={}
    for ch,b in zs:
        c=-(cmath.exp(-2j*math.pi*val(ch,i))-cmath.exp(-2j*math.pi*val(ch,j)))/g
        k=round(cmath.phase(b),9); C[k]=C.get(k,0)+c
    return C
M=int(sys.argv[1]); NS=int(sys.argv[2]); K=int(sys.argv[3]); maxpairs=int(sys.argv[4])
G,val,r2,zs=setup(M); g=len(G)
pairs=[(i,j) for i in range(g) for j in range(i+1,g)][:maxpairs]
res=[]
for i,j in pairs:
    C=coef(G,val,zs,i,j); bias=-(r2[i]-r2[j])/g
    angs=[(k,c) for k,c in C.items() if abs(c)>1e-12]
    zb={round(cmath.phase(b),9):b for ch,b in zs}
    t=[0,0,0]
    for n in range(10001,10001+NS):
        s=sum((c*zb[k]**n).real for k,c in angs)+(bias if n%2==0 else 0)
        t[0 if s>1e-9 else (1 if s>-1e-9 else 2)]+=1
    li=[0,0,0]; keys=sorted(set(round(abs(k),9) for k,_ in angs))
    for r in range(K):
        th={kk:random.random()*2*math.pi for kk in keys}
        s=sum((c*cmath.exp(1j*(th[round(abs(k),9)] if k>=0 else -th[round(abs(k),9)]))).real for k,c in angs)+(bias if r%2==0 else 0)
        li[0 if s>1e-9 else (1 if s>-1e-9 else 2)]+=1
    res.append((G[i],G[j],[x/NS for x in t],[x/K for x in li]))
    print(M,G[i],G[j],'true ahead/tie/behind',['%.4f'%(x/NS) for x in t],'LI',['%.4f'%(x/K) for x in li],flush=True)
json.dump(res,open('dens_%d.json'%M,'w'))

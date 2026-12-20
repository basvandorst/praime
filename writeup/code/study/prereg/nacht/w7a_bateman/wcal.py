from lib import *
F=fam()
E=['F01','F03','F06','F07','F09','F10','F12','F13','F15','F22','F23','F25']
rs=[];tot=0;num=0
for i in E:
    C=locC(i); R=load('train/%s.txt'%i); ms=sorted(R)[-3:]
    for m in ms:
        cells=R[m]; I=sum(v[1] for v in cells.values()); N=max(N for (cl,N) in cells)
        nv=C*2**m*pi2(N)/2**N
        rs.append((i,m,I,nv,(I-nv)**2/nv)); 
for r in rs: print('%s m=%d I=%d naive=%.1f z2/w=%.2f'%r)
import statistics
print('mean w',statistics.mean(r[4] for r in rs),'median',statistics.median(r[4] for r in rs))

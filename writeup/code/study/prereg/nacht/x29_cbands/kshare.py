import math,json
exec(open('tab15.py').read())
from ana29 import rdall
from bands import BANDS,FINE,wshare
xs=[int(l) for l in open('cal/lgrid/xs.txt')]
K=[];S4=[];S8=[]
for x in xs:
    l=rdall(f'cal/lgrid/l{x}.txt');Dt=diag_th(x)
    k=l['sumElin2']/x/x
    lb=[l['lbin'][b]/x/x for b in range(32)]
    K.append(k);S4.append([sum(lb[a:b]) for a,b in BANDS]);S8.append([sum(lb[a:b]) for a,b in FINE])
n=len(xs);Km=sum(K)/n
k4=[sum(s[i] for s in S4)/n for i in range(4)];k8=[sum(s[i] for s in S8)/n for i in range(8)]
sh4=[v/Km for v in k4];sh8=[v/Km for v in k8]
sd4=[math.sqrt(sum((s[i]/k-sh4[i])**2 for s,k in zip(S4,K))/(n-1)) for i in range(4)]
blocks=8;bs=n//blocks
bm=[[sum(S4[j][i] for j in range(bb*bs,(bb+1)*bs))/sum(K[bb*bs:(bb+1)*bs]) for i in range(4)] for bb in range(blocks)]
se4=[math.sqrt(sum((m[i]-sh4[i])**2 for m in bm)/(blocks-1)/blocks) for i in range(4)]
print('K mean',Km,'n',n,'range',min(K),max(K))
print('share4',[round(v,4) for v in sh4],'per-x sd',[round(v,4) for v in sd4],'block se',[round(v,4) for v in se4])
print('share8',[round(v,4) for v in sh8])
om4=[wshare(a,b) for a,b in BANDS]
print('clin(b) at K=1.771',[round(0.4346*1.771*s/o,3) for s,o in zip(sh4,om4)])
json.dump({'share4':sh4,'share8':sh8,'se4':se4,'sd4':sd4,'Kmean':Km,'n':n},open('kshare.json','w'),indent=1)

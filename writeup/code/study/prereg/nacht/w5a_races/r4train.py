import json,sys
from predict import model
ex=json.load(open(sys.argv[1])); n0,n1=int(sys.argv[2]),int(sys.argv[3])
viol=0;tot=0;mx=0
for M in map(int,open('moduli.txt').read().split()):
    G,F,Bk,Bu=model(M,n1); E=ex[str(M)]
    for n in range(n0,n1+1):
        pi=E['pi'][str(n)]
        for i in range(len(G)):
            for j in range(i+1,len(G)):
                if abs(F[n][i]-F[n][j])<1e-9:
                    tot+=1; d=abs(n*(pi[i]-pi[j])/2**(n/2)); B=Bk[n][i]+Bk[n][j]+Bu[n]
                    mx=max(mx,d/B)
                    if d>B: viol+=1
print('leading ties',tot,'violations',viol,'max ratio %.3f'%mx)

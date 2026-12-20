import json, math
from r5lim import limfun
sv={}
for line in open('sieve_test.txt'):
    p=line.split()
    if p[0]=='M': sv.setdefault(int(p[2]),{})[int(p[1])]=list(map(int,p[3:]))
ex=json.load(open('exact120_test.json'))
P=json.load(open('PRED_1.json')); P1b=json.load(open('PRED_1b.json'))
mods=list(map(int,open('moduli.txt').read().split()))
def counts(M,n):
    G=ex[str(M)]['G']
    if n<=32: return dict((r,sv[M][n][r]) for r in G)
    return dict(zip(G,ex[str(M)]['pi'][str(n)]))
for M in mods:
    for n in range(25,33):
        assert sum(counts(M,n).values())==sum(ex[str(M)]['pi'][str(n)])
bad=0;cells=0
for M in mods:
    G=ex[str(M)]['G']
    for n in range(25,33):
        c=counts(M,n); pr=P1b[str(M)][str(n)]
        for r,v in zip(G,pr):
            cells+=1; bad+=c[r]!=v
print('R1b cells',cells,'bad',bad)
ok=wr=0; wrongs=[]; absn={}
for M in mods:
    for n,lst in P['R2_leaders'][str(M)].items():
        n=int(n); c=counts(M,n)
        for a,b,s in lst:
            d=c[a]-c[b]
            if d!=0 and (d>0)==(s>0): ok+=1
            else: wr+=1; wrongs.append((M,n,a,b,s,d))
print('R2 correct',ok,'wrong',wr,wrongs[:5])
for M in mods:
    G=ex[str(M)]['G']; g=len(G)
    if M.bit_length()-1<3: continue
    shares=[]
    for n in range(113,121):
        nt=g*(g-1)//2-len(P['R3_orbit_ties'][str(M)][str(n)])
        if nt: shares.append(1-len(P["R2_leaders"][str(M)][str(n)])/nt)
    if shares: absn[M]=max(shares)
print('R2 secondary max abstention share n=113..120:',max(absn.values()),'worst modulus',max(absn,key=absn.get),'(claim < 0.15)')
for M in ():
    print('   abstention share by n',M,[round(1-len(P['R2_leaders'][str(M)][str(n)])/(len(ex[str(M)]['G'])*(len(ex[str(M)]['G'])-1)//2-len(P['R3_orbit_ties'][str(M)][str(n)])),3) for n in (25,32,40,60,80,100,120)])
miss=0;tot=0
for M in mods:
    for n,lst in P['R3_orbit_ties'][str(M)].items():
        c=counts(M,int(n))
        for a,b in lst:
            tot+=1; miss+=c[a]!=c[b]
print('R3 orbit ties',tot,'misses',miss)
fa=0
for n in range(25,121):
    c=counts(7,n)
    if n%3: fa+= not (c[1]==c[2]==c[3])
    else: fa+= not (c[2]==c[3] and c[1]<c[2])
print('R3a W law failures',fa)
fb=0
for M in (4,5,12):
    G=ex[str(M)]['G']; o=[x for x in G if x!=1][0]
    for n in range(25,121):
        c=counts(M,n)
        fb+= not (c[1]==c[o] if n%2 else c[1]<c[o])
print('R3b t^2 law failures',fb)
from predict import model
viol=0;tot=0;mx=0
for M in mods:
    G,F,Bk,Bu=model(M,120); ix={r:i for i,r in enumerate(G)}
    for n,lst in P['R4_leading_ties'][str(M)].items():
        n=int(n); c=counts(M,n)
        for a,b in lst:
            i,j=ix[a],ix[b]; tot+=1
            d=abs(n*(c[a]-c[b])/2**(n/2)); B=Bk[n][i]+Bk[n][j]+Bu[n]
            mx=max(mx,d/B); viol+=d>B
print('R4 leading ties',tot,'violations',viol,'max ratio %.4f'%mx)
for M in (8,15,16,17):
    G,lim=limfun(M); ok=bad=0
    for n in range(25,121):
        L=lim(n); c=counts(M,n)
        for i in range(len(G)):
            for j in range(i+1,len(G)):
                d=L[i]-L[j]
                if abs(d)<1e-9: continue
                s=c[G[i]]-c[G[j]]
                if s!=0 and (s>0)==(d>0): ok+=1
                else: bad+=1
    print('R5',M,'ok',ok,'bad',bad)
lt=set()
for M in mods:
    for n,lst in P['R4_leading_ties'][str(M)].items():
        for a,b in lst: lt.add((M,int(n),a,b))
inlt=sum(1 for w in wrongs if (w[0],w[1],w[2],w[3]) in lt); signerr=sum(1 for w in wrongs if w[5]!=0)
print('R2 wrong that are R4 leading ties',inlt,'of',len(wrongs),'; sign errors (nonzero diff)',signerr, '; min n of a wrong', min(w[1] for w in wrongs))

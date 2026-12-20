import pickle, itertools
ess,mats=pickle.load(open('/tmp/prime/scout/h0106.pkl','rb'))
by={}
for M in mats: by.setdefault(M[1][1],[]).append(M)
print({c:len(by[c]) for c in sorted(by)[:8]})
def add(*Ms): return tuple(tuple(sum(M[i][j] for M in Ms) for j in range(3)) for i in range(3))
sols=[]
for trio in itertools.combinations(by[89],3):
    for m in by[109]:
        S=add(*trio,m)
        if len({t for r in S for t in r})==1: sols.append((trio,m,S))
print("3x89+109 solutions:",len(sols))
if sols: print(sols[0])

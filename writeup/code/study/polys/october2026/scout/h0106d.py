import pickle, itertools, sys
ess,mats=pickle.load(open('/tmp/prime/scout/h0106.pkl','rb'))
NMAX=int(sys.argv[3]) if len(sys.argv)>3 else 99
TOT=int(sys.argv[2]) if len(sys.argv)>2 else 2000
by={}
for M in mats: by.setdefault(M[1][1],[]).append(M)
cents=sorted(by)
def z(M): c=M[1][1]; return (M[0][0]-c,M[0][2]-c)
sub={}
def subsums(c,n):
    key=(c,n)
    if key not in sub:
        d={}
        for comb in itertools.combinations(by[c],n):
            s=(sum(z(M)[0] for M in comb),sum(z(M)[1] for M in comb))
            d.setdefault(s,comb)
        sub[key]=d
    return sub[key]
def search(k):
    res=[]
    def rec(i,left,rem,chosen):
        if left==0:
            if rem==0: res.append(dict(chosen))
            return
        if i>=len(cents) or cents[i]*left>rem: return
        c=cents[i]
        for n in range(min(NMAX,len(by[c]),left,rem//c),-1,-1):
            if n: chosen[c]=n
            rec(i+1,left-n,rem-n*c,chosen)
            chosen.pop(c,None)
    rec(0,k,TOT,{})
    return res
k=int(sys.argv[1])
import os
cvs=search(k); print("k",k,"center multisets:",len(cvs))
for cv in cvs:
    acc={(0,0):()}
    for c,n in cv.items():
        d=subsums(c,n); new={}
        for s1,ch1 in acc.items():
            for s2,ch2 in d.items():
                s=(s1[0]+s2[0],s1[1]+s2[1])
                if s not in new: new[s]=ch1+ch2
        acc=new
    if (0,0) in acc:
        Ms=acc[(0,0)]
        S=[[sum(M[i][j] for M in Ms) for j in range(3)] for i in range(3)]
        print("FOUND",cv,"cellsum",S,"distinct",len(set(Ms))==len(Ms))
        pickle.dump(Ms,open(f'/tmp/prime/scout/h0106_k{k}_{TOT}_n{NMAX}.pkl','wb'))
        break
else: print("none for k",k)

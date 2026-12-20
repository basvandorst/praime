import itertools
def kmax(n, m, allow_zero):
    best=0;cnt=0;ex=None
    nz=[a for a in range(1,m)]
    starts=itertools.product(nz,repeat=n)
    def run(start):
        seq=list(start); s=sum(seq)%m; k=n
        while k<60*n:
            nxt=s%m
            if nxt==0: return k
            seq.append(nxt); s=s+nxt-seq[-1-n]; k+=1
        return None
    cands=[]
    for st in starts:
        cands.append(st)
        if allow_zero:
            for i in range(n):
                cands.append(st[:i]+(0,)+st[i+1:])
        for st2 in cands:
            k=run(st2)
            if k is None: return ('inf',st2)
            if k>best: best=k;cnt=1;ex=st2
            elif k==best: cnt+=1
        cands=[]
    return best,cnt,ex
for n in range(3,18,2):
    print(n, "mod3 (one 3 allowed):", kmax(n,3,True))
for n in (3,5,7,9):
    print(n, "mod5 (one 5 allowed):", kmax(n,5,True))

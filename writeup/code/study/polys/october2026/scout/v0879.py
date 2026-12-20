import itertools
def kmax_mod3(n):
    best=0;cnt=0;ex=None
    for start in itertools.product((1,2),repeat=n):
        seq=list(start); s=sum(seq)%3; k=n
        while k<400:
            nxt=s%3
            if nxt==0: break
            seq.append(nxt); s=s+nxt-seq[-1-n]; k+=1
        if k==400: return ('inf',start)
        if k>best: best=k;cnt=1;ex=start
        elif k==best: cnt+=1
    return best,cnt,ex
for n in range(3,20,2):
    print(n, kmax_mod3(n))

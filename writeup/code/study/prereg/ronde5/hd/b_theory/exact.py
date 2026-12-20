from lf import *
def Ssums(P,m,log=None):
    # S_n as integer vectors over Z[zeta_m] (coeff list length m, no reduction)
    if log is None: log=logtable(P)
    e=deg(P); N=(1<<e)-1; s=N//m
    c=[[0]*m for _ in range(e)]
    for f in range(1,1<<e): c[deg(f)][(log[f]*s//1)%N//(N//m) if False else ((log[f]*s)%N)//s]+=1
    S=[]; acc=[0]*m
    for n in range(e):
        acc=[a+b for a,b in zip(acc,c[n])]; S.append(acc[:])
    return S
def normvec(v):
    mn=min(v); return tuple(x-mn for x in v)
if __name__=="__main__":
    import sys
    e=int(sys.argv[1]); m=int(sys.argv[2])
    for Ps in sys.argv[3:]:
        P=int(Ps,2); S=Ssums(P,m)
        print(Ps,[normvec(v) for v in S[:-1]])

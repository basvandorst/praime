from lawg import Gg
from np import params
def ell(k,q):
    s=0
    while k: s+=k%q; k//=q
    return s
def LBT(k,q,d):
    p,r=params(q); N=q**d-1
    return min(ell((k*p**i)%N,q)//(q-1) for i in range(r))
for q,d in [(4,3),(4,4),(4,5),(4,6),(8,3),(8,4),(9,3),(9,4),(3,6),(5,4)]:
    N=q**d-1
    diff=[(k,Gg(k,q,d),LBT(k,q,d)) for k in range(1,N) if Gg(k,q,d)!=LBT(k,q,d)]
    lt=sum(1 for x in diff if x[1]<x[2]); gt=sum(1 for x in diff if x[1]>x[2])
    print(q,d,'k with G != L_BT:',len(diff),'G<L',lt,'G>L',gt,diff[:4])

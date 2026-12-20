ex1=[[37,11,17,23,2],[79,73,59,71,61],[29,43,31,7,83],[41,47,19,13,97],[5,53,3,89,67]]
ex2=[[37,151,379,277,59,401,29,439,3,7],[83,229,23,11,397,13,167,461,43,463],[311,499,479,227,109,431,61,107,541,149],[491,191,281,457,101,53,241,127,97,179],[139,523,193,349,71,449,67,337,239,73],[421,383,103,263,163,251,137,19,5,131],[359,373,293,173,17,41,31,521,257,79],[331,353,433,271,113,317,419,197,409,2],[157,47,89,443,283,467,313,389,233,181],[487,509,223,269,503,211,199,367,347,307]]
def matching(A,T):
    n=len(A); match=[-1]*n
    def dfs(u,seen):
        for v in range(n):
            if A[u][v]<=T and not seen[v]:
                seen[v]=True
                if match[v]<0 or dfs(match[v],seen):
                    match[v]=u; return True
        return False
    return sum(dfs(u,[False]*n) for u in range(n))==n, match
def bottleneck(A):
    vals=sorted({x for r in A for x in r}); lo,hi=0,len(vals)-1
    while lo<hi:
        mid=(lo+hi)//2
        if matching(A,vals[mid])[0]: hi=mid
        else: lo=mid+1
    ok,m=matching(A,vals[lo]); return vals[lo],sorted(A[m[v]][v] for v in range(len(A)))
print(bottleneck(ex1)); print(bottleneck(ex2))

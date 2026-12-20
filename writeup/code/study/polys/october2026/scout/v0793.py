import sys, itertools, gmpy2, time
sys.setrecursionlimit(10000)
def solve(K, cap=3_000_000, sets=None):
    E=K*(K-1)//2; extra=0 if K%2 else (K-2)//2; Lmin=E+extra+1
    pid={}
    best=None
    for S in (sets or itertools.combinations(range(10),K)):
        S=list(S); idx={d:i for i,d in enumerate(S)}
        pairs={}
        n=0
        for i in range(K):
            for j in range(i+1,K): pairs[(i,j)]=n; pairs[(j,i)]=n; n+=1
        nodes=0; found=None
        deg=[K-1]*K  # uncovered degree
        cov=0; path=[]
        def comps_ok(c, r):
            # odd count among uncovered
            o=sum(1 for v in range(K) if deg[v]&1)
            need = (o-2)//2 if deg[c]&1 else o//2
            if need<0: need=0
            if need>r: return False
            # components of uncovered graph
            seen=0; comps=0
            for v in range(K):
                if deg[v]==0 or seen>>v&1: continue
                comps+=1; stack=[v]; seen|=1<<v
                while stack:
                    x=stack.pop()
                    for y in range(K):
                        if y!=x and not (seen>>y&1) and not (cov>>pairs[(x,y)]&1):
                            seen|=1<<y; stack.append(y)
            if deg[c]==0 and comps>0: comps+=1
            return max(need, comps-1)<=r
        def dfs(c, steps, cov_):
            nonlocal nodes, found, cov
            if found is not None: return
            nodes+=1
            if nodes>cap: return
            R=Lmin-1-steps
            U=E-bin(cov_).count('1')
            if R==0:
                if U==0:
                    s=''.join(str(S[v]) for v in path)
                    if s[-1] in '1379' and gmpy2.is_prime(int(s)): found=s
                return
            if U>R: return
            if not comps_ok(c, R-U): return
            for v in range(K):
                if v==c: continue
                e=pairs[(c,v)]; new=not (cov_>>e&1)
                if not new and (R-U)==0: continue
                if new: deg[c]-=1; deg[v]-=1; cov=cov_|(1<<e)
                else: cov=cov_
                path.append(v)
                dfs(v, steps+1, cov)
                path.pop()
                if new: deg[c]+=1; deg[v]+=1
                cov=cov_
                if found is not None: return
        for s0 in range(K):
            if S[s0]==0: continue
            if K%2==1 and S[s0] not in (1,3,7,9): continue
            path=[s0]
            dfs(s0,0,0)
            if found is not None: break
        if nodes>cap: print('  cap hit for set',S, file=sys.stderr)
        if found and (best is None or int(found)<int(best)): best=found; print('  K',K,'set',S,'->',found,'nodes',nodes,file=sys.stderr)
    return Lmin,best
if __name__=='__main__':
    K=int(sys.argv[1]); cap=int(sys.argv[2]) if len(sys.argv)>2 else 3_000_000
    t=time.time(); Lmin,best=solve(K,cap)
    print('K',K,'Lmin',Lmin,'best',best,'len',len(best) if best else None,'t',round(time.time()-t,1))

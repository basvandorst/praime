"""h225 (2, corrected): sub-piece location with a complete three-distance walk.
Fixes over locate.py: (a) record denominators computed from the CF of alpha/q with the
DENOMINATOR as the step, verified |r| strictly decreasing; (b) Slater's return times need the
previous record too, so candidate gaps = all records + sums of consecutive records;
(c) the Ostrowski greedy is iterated to convergence.
Diagnostics (brute-force miss check) are counted separately from algorithm operations."""
import json, math

OPS = {'cf':0,'greedy':0,'walk':0,'subpieces':0,'emitted':0}

def signed(v,q):
    v%=q
    return v-q if v>q//2 else v

def records(alpha,q,cap):
    """(Q, signed(alpha*Q,q)) for convergent denominators Q<=cap of alpha/q,
    |r| strictly decreasing.  Q>=1 always (a zero step would loop forever)."""
    out=[]; best=None
    aa,bb=alpha%q,q
    Qm1,Q0=0,1
    while True:
        if Q0>=1 and Q0<=cap:
            r=signed(alpha*Q0,q)
            if best is None or abs(r)<best:
                out.append((Q0,r)); best=abs(r)
        if aa==0 or Q0>cap: break
        c=bb//aa; bb,aa=aa,bb%aa
        Qm1,Q0=Q0,c*Q0+Qm1
        OPS['cf']+=1
    return out

def near_lin(alpha,beta,q,E,N):
    """all u in [0,N) with |signed(alpha u + beta)| <= E."""
    if N<=0: return []
    alpha%=q
    if alpha==0:
        return list(range(N)) if abs(signed(beta,q))<=E else []
    rec=records(alpha,q,N)
    if not rec: rec=[(1,signed(alpha,q))]
    # --- Ostrowski greedy, iterated to convergence ---
    u,v=0,signed(beta,q)
    improved=True
    while improved and abs(v)>E:
        improved=False
        for Q,r in reversed(rec):
            while abs(v)>E and u+Q<N and abs(signed(v+r,q))<abs(v):
                u+=Q; v=signed(v+r,q); OPS['greedy']+=1; improved=True
    if abs(v)>E or u>=N: return []
    # --- candidate gaps: records + sums of consecutive records (Slater) ---
    Qs=[Q for Q,_ in rec]
    cands=sorted({Q for Q in Qs if Q<=N} | {Qs[i]+Qs[i+1] for i in range(len(Qs)-1) if Qs[i]+Qs[i+1]<=N})
    if not cands: cands=[1]
    def ok(t): return 0<=t<N and abs(signed(alpha*t+beta,q))<=E
    # walk left to the first solution
    cur=u
    while True:
        best=None
        for s in cands:
            OPS['walk']+=1
            if ok(cur-s): best=cur-s if best is None else max(best,cur-s)
        if best is None: break
        cur=best
    sols=[]
    while cur<N:
        sols.append(cur); OPS['emitted']+=1
        best=None
        for s in cands:
            OPS['walk']+=1
            if ok(cur+s): best=cur+s if best is None else min(best,cur+s)
        if best is None: break
        cur=best
    return sols

def locate_piece(Y,x0,N,M):
    q=x0**3; a2,a1,a0=Y,-Y*x0,Y*x0*x0
    lp=max(1,math.isqrt(max(1,q//(a2*M))))          # A*lp^2 <= 1/M
    out=[]; t0=0
    while t0<N:
        L=min(lp,N-t0); OPS['subpieces']+=1
        E=q//M + a2*L*L + 1
        out+=[t0+u for u in near_lin(2*a2*t0+a1, a2*t0*t0+a1*t0+a0, q, E, L)]
        t0+=L
    return sorted(set(out)),lp

def brute(Y,x0,N,M):
    q=x0**3; a2,a1,a0=Y,-Y*x0,Y*x0*x0; thr=q//M
    return [t for t in range(N) if abs(signed(a2*t*t+a1*t+a0,q))<=thr]

if __name__=='__main__':
    res=[]
    print(f"{'Y':>8} {'x0':>10} {'N':>7} {'M':>6} {'ellp':>6} {'true':>6} {'found':>6} {'miss':>5} {'ops':>8} {'ops/N':>7}")
    for Y in (10**8,10**10,10**12):
        for frac in (0.5,0.7,1.0):
            x0=int(frac*math.isqrt(Y)); N=max(8,int((x0**4/Y)**(1/3))); M=max(2,int(4*math.sqrt(N)))
            for k in OPS: OPS[k]=0
            found,lp=locate_piece(Y,x0,N,M)
            tr=brute(Y,x0,N,M); miss=[t for t in tr if t not in set(found)]
            ops=OPS['cf']+OPS['greedy']+OPS['walk']+OPS['subpieces']
            res.append(dict(Y=Y,x0=x0,N=N,M=M,ellp=lp,true=len(tr),found=len(found),miss=len(miss),
                            ops=ops,detail=dict(OPS),ops_over_N=ops/N,ops_over_sqrtN=ops/math.sqrt(N)))
            print(f"{Y:>8.0e} {x0:>10} {N:>7} {M:>6} {lp:>6} {len(tr):>6} {len(found):>6} {len(miss):>5} {ops:>8} {ops/N:>7.2f}")
    json.dump(res,open('locate2.json','w'),indent=1)
    print("\nwrote locate2.json")

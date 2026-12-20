import sys,random,time,math
exec(open('h0419.py').read().split('start=time.time()')[0])
start=time.time(); tries=0
while time.time()-start<105:
    S=random.choice(Ss)
    tgt=(S,P*val(S,2),P*val(S,3),P*val(S,5),P*val(S,7))
    pool=[q for q in cands if q<S]
    if len(pool)<40: continue
    random.shuffle(pool)
    rest=pool[:34]; others=pool[34:]
    tot=(0,0,0,0,0)
    for q in rest: tot=add(tot,vec[q])
    half=tuple(x/2 for x in tot)
    base=[]; bv=(0,0,0,0,0)
    random.shuffle(others)
    for q in others:
        nb=add(bv,vec[q])
        if tgt[0]-nb[0] < half[0]*0.6: continue
        base.append(q); bv=nb
        R=sub(tgt,bv)
        if R[0]<half[0]*1.4 and all(abs(R[i]-half[i])<=3 for i in range(1,5)): break
    R=sub(tgt,bv)
    if not (R[0]<half[0]*1.4 and all(abs(R[i]-half[i])<=4 for i in range(1,5))): continue
    tries+=1
    Lcur=R[0]
    h1=subsets(rest[:17]); h2=subsets(rest[17:])
    for k,l1 in h1.items():
        need=sub(R,k)
        if need in h2:
            Q=sorted(base+l1+h2[need])
            s=sum(Q); sig=math.prod(q+1 for q in Q)
            print('FOUND P',P,'S',S,'k',len(Q),'ok',sig==(s*2**len(Q))**P); print(Q); print('N=',math.prod(Q)); sys.exit()
print('none, tries',tries)

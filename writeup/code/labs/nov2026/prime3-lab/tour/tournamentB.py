import subprocess, sys, itertools, json, time
DEG=[int(x) for x in sys.argv[1].split(',')]; C=int(sys.argv[2]); BOUNDS=[int(float(x)) for x in sys.argv[3].split(',')]; out=sys.argv[4]
cands=[(d,cs) for d in DEG for cs in itertools.product(range(-C,C+1),repeat=d) if cs[-1]!=0]
first={}; t0=time.time(); alive=cands
for B in BOUNDS:
    nxt=[]
    for d,cs in alive:
        r=subprocess.run(['./tour','-k','1','range','1',str(B),'poly',str(d),'1']+[str(c) for c in cs],capture_output=True,text=True)
        L=r.stdout.split()
        if L: first[(d,cs)]=int(L[0])
        else: nxt.append((d,cs))
    print("bound %d: %d wheels tested, %d still without a mistake (%.0f s)"%(B,len(alive),len(nxt),time.time()-t0),flush=True)
    alive=nxt
    json.dump({'first':[(d,list(cs),v) for (d,cs),v in first.items()],'alive':[(d,list(cs)) for d,cs in alive],'bound':B},open(out,'w'))
for d in DEG:
    f=sorted([(v,cs) for (dd,cs),v in first.items() if dd==d],reverse=True)
    print("degree %d: latest first mistakes: %s"%(d,f[:8]))
    print("   still without a mistake up to %d: %d: %s"%(BOUNDS[-1],len([1 for dd,cs in alive if dd==d]),[cs for dd,cs in alive if dd==d][:40]))

import subprocess, itertools, sys
LIST=sys.argv[1]
tot=0; worst=[]
for d in (2,3):
    bad=0; n_w=0
    for cs in itertools.product(range(-3,4),repeat=d):
        if cs[-1]==0: continue
        r=subprocess.run(['./tour','list',LIST,'polym',str(d),'1']+[str(c) for c in cs],capture_output=True,text=True)
        L=[int(x) for x in r.stdout.split()]; n_w+=1
        if L: bad+=1; worst.append((d,cs,len(L),L[:3]))
    print("degree %d: %d wheels; wheels fooled by a number that does not fit (x^n != x): %d"%(d,n_w,bad),flush=True)
for w in worst[:25]: print("   ",w)
for r in (5,7,8,9,11,12,13,16,17,19):
    c=[0]*(r-1)+[1]
    L=subprocess.run(['./tour','list',LIST,'polym',str(r),'1']+[str(x) for x in reversed(c)],capture_output=True,text=True).stdout.split()
    print("ring %d: liars with n != 1 mod r: %d %s"%(r,len(L),[(int(x),int(x)%r) for x in L[:4]]))

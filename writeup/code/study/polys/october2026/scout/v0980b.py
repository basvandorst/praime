import collections, time
def fast(a0):
    a=a0; terms=1; dcount=collections.Counter(); entry=[]
    while True:
        s=str(a); k=len(s); x=int(s[0])
        top=(x+1)*10**(k-1)
        y=a%10
        entry.append((k,x,y))
        per=10//(2 if x%2==0 else 1) if x!=5 else 2
        per={1:10,2:5,3:10,4:5,5:2,6:5,7:10,8:5,9:10}[x]
        cyc=[(y+i*x)%10 for i in range(per)]
        csum=sum(10*c+x for c in cyc)
        full=max(0,(top-a-100*per)//csum)
        if full>0:
            a+=full*csum; terms+=full*per
            for c in cyc: dcount[10*c+x]+=full
        while True:
            y=a%10; nxt=a+10*y+x
            if nxt>=top: break
            a=nxt; terms+=1; dcount[10*y+x]+=1
        y=a%10; base=a+10*y; nxt=None
        for z in range(1,10):
            c=base+z
            if int(str(c)[0])==z: nxt=c;break
        if nxt is None: return a,terms,dcount,entry
        dcount[nxt-a]+=1; a=nxt; terms+=1
for a0 in (1,2):
    t=time.time(); last,n,dc,entry=fast(a0)
    print('start',a0,'terms',n,'last',last,'time',round(time.time()-t,2))
    print('  D=5,55:',dc[5],dc[55],' D=15,65:',dc[15],dc[65],' D=4,24,44,64,84:',[dc[k] for k in (4,24,44,64,84)],' max count D:',dc.most_common(2))
    cls=collections.defaultdict(list)
    for k,x,y in entry:
        if x==5: cls[5].append((k,y%5))
        elif x%2==0: cls[x].append((k,y%2))
    print('  x=5 entry pair class (decade, y mod 5):',cls[5])
    for x in (2,4,6,8): print('  x=%d entry parity (decade, y mod 2):'%x,cls[x])

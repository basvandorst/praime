import math,re
cp=None;D={}
for line in open('walk1e10.txt'):
    t=line.split()
    if t[0]=='CP': cp=int(t[1]); D[cp]={}
    elif t[0]=='PAIRS':
        q=int(t[1]); m={}
        for kv in t[2:]:
            ab,v=kv.split(':'); a,b=map(int,ab.split(',')); m[(a,b)]=int(v)
        D[cp][q]=m
    elif t[0]=='GAPS': D[cp]['gaps']={int(k):int(v) for k,v in (kv.split(':') for kv in t[1:])}
print('R3 base 10')
prevr=None;Ds=[]
for x in sorted(D):
    m=D[x][10];tot=sum(m.values());rep=sum(v for (a,b),v in m.items() if a==b);r=rep/tot
    d=(0.25-r)*math.log(x);Ds.append((x,d))
    print(f'  x=1e{round(math.log10(x))} r={r:.5f} below={r<0.25} incr={prevr is None or r>prevr} D={d:.4f}');prevr=r
dd=[d for x,d in Ds if x>=1e7];print('  D range 1e7..1e10',min(dd),max(dd),'spread vs mean',(max(dd)-min(dd))/(sum(dd)/len(dd)))
print('R4')
ok=0;n=0
for q in (3,7,12):
    for x in sorted(D):
        if x<1e5: continue
        m=D[x][q];tot=sum(m.values());f={}
        for (a,b),v in m.items(): f[a]=f.get(a,0)+v
        base=sum((v/tot)**2 for v in f.values());r=sum(v for (a,b),v in m.items() if a==b)/tot
        n+=1;ok+=r<base
        print(f'  q={q} x=1e{round(math.log10(x))} r={r:.5f} base={base:.5f} reldef={(base-r)/base:.4f}')
print('  R4 checks below baseline',ok,'of',n)
print('R9')
prev=None
for x in sorted(D):
    g=D[x]['gaps'];ch=max(g,key=g.get);ratio=g.get(6,0)/g[2]
    print(f'  x=1e{round(math.log10(x))} champion={ch} N6/N2={ratio:.4f} incr={prev is None or ratio>prev}');prev=ratio
print('R8 records p>1e4: g/ln^2 p')
for line in open('walk1e10.txt'):
    t=line.split()
    if t[0]=='REC' and int(t[2])>1e4: g,p=int(t[1]),int(t[2]);print(f'  {g} after {p}: {g/math.log(p)**2:.3f}')

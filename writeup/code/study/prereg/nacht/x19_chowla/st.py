import sys,math
for fn in sys.argv[1:]:
    rows=[list(map(float,l.split())) for l in open(fn)]
    x=rows[0][0]
    out=[]
    for c,name in [(1,'rad_sqf'),(2,'rmf_mu'),(3,'rad_full'),(4,'rmf_lam')]:
        v=[r[c]-1 for r in rows]; m=sum(v)/len(v); s=math.sqrt(sum((a-m)**2 for a in v)/(len(v)-1))
        out.append(f"{name}: mean {m:+.5f} sd {s:.5f} (sd*sqrt x {s*math.sqrt(x):.2f}, mean*sqrt x {m*math.sqrt(x):+.2f})")
    print(int(x),len(rows)); print('\n'.join(out))

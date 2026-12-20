import sys,math
k=int(sys.argv[1]); x=2**k
eb={};hb={}
for l in open(f"train/e{k}.txt"):
    a=l.split()
    if a[0]=='bin': eb[int(a[1])]=list(map(float,a[2:]))
for l in open(f"train/h{k}.txt"):
    a=l.split()
    if a[0]=='hbin': hb[int(a[1])]=list(map(float,a[2:]))
for b in range(32):
    E2,S2W2,D=eb[b]; d4,n3=hb[b]
    res=(E2-D-n3-d4)/D
    print(b, f"kap_bin={E2/D:.4f} t3={n3/D:.4f} t4={d4/D:.4f} res={res:+.4f} fs={6/x*(S2W2+d4)/D:.4f}")

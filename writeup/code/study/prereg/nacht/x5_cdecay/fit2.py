import math,sys
exec(open('fit.py').read().split("ys=[d[0]")[0].replace("X=int(sys.argv[1]); rows=[l.split() for l in open(sys.argv[2])]","X=4194304; rows=[l.split() for l in open('rows22.txt')]"))
for d in data:
    y,f,S,Y=d
    j=None
for i,(j,r,w) in enumerate(rows):
    j=int(j); ps=[p for p in fac(j) if p>2]; y,f,S,Y=data[i]
    L=math.log(Y)
    f+= [L*L, Y/X, 1.0 if j%5==0 else 0.0, 1.0 if j%7==0 else 0.0, sum(math.log(p)**2*p/(p-1)**2/ (p) for p in ps), sum(math.log(p)/p**2 for p in ps), sum(math.log(p)*p/(p-1)**2 for p in ps)*L, 1.0 if j%9==0 else 0.0]
base=[0,1,7,8,3,4]
for extra in ([],[9],[10],[9,10],[11],[12],[13],[14],[9,10,11,12,13,14]):
    x,sd=lsq(base+extra);print(extra,"sd %.4f"%sd)

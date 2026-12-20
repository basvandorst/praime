import sys,collections,math
q=3
def ev(dig,c):
    v=0
    for d in reversed(dig): v=(v*c+d)%q
    return v
print("q=3: residual per HL4 weight by number of linear factors of the shift, in c units (N rho_class / HL4_class), +- block sd (64 blocks)")
print("readings: weight S^2 -> equal values r_K in all classes; weight S -> r_K x (3.375, 1.688, 0.844, 0.422)")
for n in (5,7,9,11):
    N=q**n; B=64
    R=[[0.0]*B for _ in range(4)]; H=[0.0]*4
    for l in open('rows_3_%d.txt'%n):
        r=l.split(); g=int(r[0]); rho=float(r[4]); hl=float(r[5])
        dig=[]; x=g
        while x: dig.append(x%q); x//=q
        w=sum(1 for c in range(q) if ev(dig,c)==0)
        b=(g*2654435761>>7)%B
        R[w][b]+=rho; H[w]+=hl
    Ht=sum(H); out=[]
    for w in range(4):
        tot=sum(R[w]); m=tot/B; sd=math.sqrt(sum((v-m)**2 for v in R[w])/(B-1)*B)
        out.append("%+.2f +- %.2f"%(N*tot/H[w],N*sd/H[w]))
    tot=sum(sum(R[w]) for w in range(4))
    print("n=%2d  r_K=%+.3f | 0: %s | 1: %s | 2: %s | 3: %s"%(n,N*tot/Ht,out[0],out[1],out[2],out[3]))

import math
q=3
def ev(dig,c):
    v=0
    for d in reversed(dig): v=(v*c+d)%q
    return v
Ival={5:48,7:312,9:2184,11:16104}
print("q=3: residual per Poisson weight by number of linear factors: phi_class = -(sum rho over class)/(sum of A over class), +- block sd")
for n in (5,7,9,11):
    N=q**n; B=64; I=Ival[n]; base=I*I/N
    R=[[0.0]*B for _ in range(4)]; P=[0.0]*4; cnt=[0]*4
    for l in open('rows_3_%d.txt'%n):
        r=l.split(); g=int(r[0]); S=float(r[2]); rho=float(r[4])
        dig=[]; x=g
        while x: dig.append(x%q); x//=q
        w=sum(1 for c in range(q) if ev(dig,c)==0)
        b=(g*2654435761>>7)%B
        R[w][b]+=rho; P[w]+=2*base*S; cnt[w]+=1
    out=[]
    for w in range(4):
        tot=sum(R[w]); m=tot/B; sd=math.sqrt(sum((v-m)**2 for v in R[w])/(B-1)*B)
        out.append("%+.4f +- %.4f"%(-tot/P[w],sd/P[w]))
    tot=sum(sum(R[w]) for w in range(4))
    print("n=%2d total phi=%+.4f | 0: %s | 1: %s | 2: %s | 3: %s | Poisson shares %s"%(n,-tot/sum(P),out[0],out[1],out[2],out[3]," ".join("%.3f"%(p/sum(P)) for p in P)))

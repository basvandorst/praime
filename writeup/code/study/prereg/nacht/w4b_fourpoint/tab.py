import sys,re,glob
def parse(fn):
    d={'deg':{}}
    for L in open(fn):
        w=L.split()
        if not w: continue
        if w[0]=='n': d['n']=int(w[1]); d['I']=float(w[5]); d['base']=float(w[7])
        if w[0]=='kappa': d['kappa']=float(w[1])
        if w[0]=='deg': d['deg'][int(w[1])]=[float(x) for x in w[2:]]
        if w[0]=='hatE(0)^2/norm': d['minor']=float(w[5])
    return d
if __name__=='__main__':
    files=sys.argv[1:]
    print("n  kappa    T  lin(T)   cross(T)  rest(T)  | lin(T-1) rest(T-1) | n2*(rest)")
    for fn in files:
        d=parse(fn); n=d['n']; T=n//2-1
        lin=sum(d['deg'][D][1] for D in d['deg'] if D<=T); cr=sum(d['deg'][D][2] for D in d['deg'] if D<=T)
        lin1=sum(d['deg'][D][1] for D in d['deg'] if D<=T-1); cr1=sum(d['deg'][D][2] for D in d['deg'] if D<=T-1)
        print(f"{n} {d['kappa']:.5f} {T:2d} {lin:.5f} {cr:+.5f} {d['kappa']-lin-cr:.5f} | {lin1:.5f} {d['kappa']-lin1-cr1:.5f}")

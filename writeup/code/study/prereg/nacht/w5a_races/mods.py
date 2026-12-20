def deg(a): return a.bit_length()-1
def pmod(a,p):
    dp=deg(p)
    while a and deg(a)>=dp: a^=p<<(deg(a)-dp)
    return a
def clmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1; b>>=1
    return r
def irreducible(f):
    d=deg(f)
    for g in range(2,1<<(d//2+1)):
        if deg(g)>=1 and 2*deg(g)<=d and pmod(f,g)==0: return False
    return True
irr=[f for D in range(2,7) for f in range(1<<D,2<<D) if irreducible(f)]
T,T1,W=2,3,7
comp=[clmul(W,c) for c in (0b1011,0b1101)]+[4,8,16,32,64,5,15,17,clmul(W,W),clmul(4,W),clmul(0b1011,0b1011),clmul(4,3)]
if __name__=='__main__':
    for f in irr+comp: print(f)

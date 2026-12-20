import array
def load(kind,n,d='train'):
    a=array.array('i'); a.frombytes(open(f'{d}/{kind}_{n}.bin','rb').read()); return a
def deg(h): return h.bit_length()-1
def wt(h): return bin(h).count('1')
def issq(h):
    return (h & 0xAAAAAAAAAAAAAAAA)==0
def clmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1;b>>=1
    return r
def pmod(a,b):
    db=b.bit_length()
    while a and a.bit_length()>=db: a^=b<<(a.bit_length()-db)
    return a
def subst1(h):
    r=0;p=1;i=0
    while h:
        if h&1: r^=p
        p=clmul(p,3);h>>=1
    return r

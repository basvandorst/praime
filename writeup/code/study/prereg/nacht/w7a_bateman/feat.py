import sys
def deg(a): return a.bit_length()-1
def pmod(a,b):
    while a and deg(a)>=deg(b): a^=b<<(deg(a)-deg(b))
    return a
def factor(f):
    fs=[];p=2
    while deg(f)>0:
        if pmod(f,p)==0:
            fs.append(p); 
            q=0;a=f
            while a and deg(a)>=deg(p): s=deg(a)-deg(p); q|=1<<s; a^=p<<s
            f=q
        else: p+=1
    return fs
def name(p):
    return '+'.join(('t^%d'%i if i>1 else 't' if i==1 else '1') for i in range(deg(p),-1,-1) if p>>i&1)
def split(c):
    a=0;b=0
    for i in range(deg(c)+1):
        if c>>i&1:
            if i%2==0: a|=1<<(i//2)
            else: b|=1<<((i-1)//2)
    return a,b
if __name__=="__main__":
  for l in open(sys.argv[1]):
      h,bits,pat=l.split()
      c=int(h,16)
      if deg(c)<int(sys.argv[2]) or deg(c)>int(sys.argv[3]): continue
      a,b=split(c)
      print('%3s %-9s %s a=%-10s b=%-10s fac(b)=%s fac(a)=%s'%(h,bits,pat,name(a),name(b),[name(x) for x in factor(b)],[name(x) for x in factor(a)] if a else '0'))

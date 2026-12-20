from runcell import *
s={2:1,3:1,6:1,7:1,8:1,9:1,0xe:1,0xf:1,0xa:-1,0xb:-1,0xc:-1,0xd:-1}
def co(k,c): return ['%x'%c]+['0']*(k-1)+['1']
bad=0
print('A: X^4+c, m=2..7')
for c in s:
  for m in range(2,8):
    S,I,E,_=cell(co(4,c),m); pr=s[c]*(-1)**m; nv,N=naive(co(4,c),m)
    ok=(abs(E)==S and (E>0)==(pr>0))
    if not ok: bad+=1
    print(' c=%x m=%d S=%d E=%d pred=%+d I=%d naive=%.1f %s'%(c,m,S,E,pr,I,nv,'' if ok else 'MISS'))
print('B: X^8+c m=2..4')
for c in s:
  for m in range(2,5):
    S,I,E,_=cell(co(8,c),m); pr=s[c]; nv,N=naive(co(8,c),m)
    ok=(abs(E)==S and (E>0)==(pr>0)); bad+=not ok
    print(' c=%x m=%d S=%d E=%d pred=%+d I=%d naive=%.2f %s'%(c,m,S,E,pr,I,nv,'' if ok else 'MISS'))
print('C: X^6+c m=2..5')
def c6(c,m):
    if c in (2,3): return (-1)**(m*(m+1)//2)
    if c in (8,0xf): return (-1)**(m*(m-1)//2)
    if c==6: return 0 if m%2==0 else (-1)**(m*(m+1)//2)
    if c==7: return 0 if m%2==0 else (-1)**(m*(m-1)//2)
    return 0
for c in s:
  for m in range(2,6):
    S,I,E,_=cell(co(6,c),m); pr=c6(c,m); nv,N=naive(co(6,c),m)
    ok=(E==pr*S); bad+=not ok
    print(' c=%x m=%d S=%d E=%d pred=%+d I=%d naive=%.2f %s'%(c,m,S,E,pr,I,nv,'' if ok else 'MISS'))
print('A4: X^4+c deg5 m=3..5')
for c in range(0x20,0x40):
    c1=c>>1&1;c2=c>>2&1;c3=c>>3&1
    forced=(c3==0 and c2==0) or (c3==1 and c1==0)
    for m in range(3,6):
        S,I,E,_=cell(co(4,c),m)
        if forced:
            pr=(-1)**c3*(-1)**m; ok=(E==pr*S)
        else: ok=(abs(E)<S)
        bad+=not ok
        if not ok: print(' MISS c=%x m=%d S=%d E=%d forced=%s'%(c,m,S,E,forced))
print('D: X^2+c sums m=2..15')
def d(c,m):
    if c in (8,0xa,0xc,0xe):
        if m%3: return 0
        return -2**(m//3) if m>=6 else None
    if c in (2,6) and m%3==2: return 0
    if c in (0x20,0x22) and m%3==1: return 0
    return None
for c in (2,6,8,0xa,0xc,0xe,0x20,0x22):
    for m in range(2,16):
        p=d(c,m)
        if p is None: continue
        S,I,E,_=cell(co(2,c),m); ok=(E==p); bad+=not ok
        if not ok: print(' MISS c=%x m=%d E=%d pred=%d'%(c,m,E,p))
print('total misses',bad)

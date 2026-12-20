import math,collections,sys
exec(open('analyse_b.py').read().split('data=collections')[0])
n=24
base=I(n)**2/2**n
rows=[]
for line in open('fold24.txt'):
    if line.startswith('#'): continue
    _,h,a,b,c=line.split(); rows.append((int(h),float(a),float(b),float(c)))
B={}
cur=None
for line in open('b_raw.txt'):
    w=line.split()
    if w[0]=='n': cur=int(w[1])
    elif w[0]=='T' and cur==n: B[int(w[1])]=int(w[2])
bad=0
for h,a,b,c in rows:
    rec=base+a+b+c
    if abs(rec-B[h])>0.5: bad+=1
print(f"C6a exactness: {len(rows)} shifts, reconstruction differs from the count on {bad} of them")
def stats(v):
    m=sum(v)/len(v); return m, math.sqrt(sum((x-m)**2 for x in v)/(len(v)-1))
sing=[(S(h)-1)*base for h,_,_,_ in rows]
peaks=[a+b for h,a,b,c in rows]
print(f"C6b mean structure: sd over shifts of (S-1)base = {stats(sing)[1]:.1f}, of class A+B = {stats(peaks)[1]:.1f}"
      f"  ratio {stats(peaks)[1]/stats(sing)[1]:.4f}")
print(f"    class A alone: sd {stats([a for h,a,b,c in rows])[1]:.1f}")
E   =[a+b+c-(S(h)-1)*base for h,a,b,c in rows]
EnoB=[a  +c-(S(h)-1)*base for h,a,b,c in rows]
EnoC=[a+b  -(S(h)-1)*base for h,a,b,c in rows]
EnoA=[  b+c-(S(h)-1)*base for h,a,b,c in rows]
for name,v in (("E (all)",E),("E without class B (quartic+ peaks)",EnoB),("E without class C (background)",EnoC),("E without class A",EnoA)):
    m,s=stats(v); print(f"  {name:<36} mean {m:+9.1f}  sd {s:9.1f}  Var/base {s*s/base:8.3f}")
cb=[b for h,a,b,c in rows]; cc=[c for h,a,b,c in rows]
print(f"\n  sd of class B contribution alone: {stats(cb)[1]:.1f}   class C alone: {stats(cc)[1]:.1f}")
print(f"  correlation of class B with E: ", end='')
def corr(x,y):
    mx=sum(x)/len(x); my=sum(y)/len(y)
    sx=math.sqrt(sum((a-mx)**2 for a in x)); sy=math.sqrt(sum((a-my)**2 for a in y))
    return sum((a-mx)*(b-my) for a,b in zip(x,y))/(sx*sy)
print(f"{corr(cb,E):+.3f}   class C with E: {corr(cc,E):+.3f}   A-minus-singular with E: {corr([a-(S(h)-1)*base for h,a,b,c in rows],E):+.3f}")

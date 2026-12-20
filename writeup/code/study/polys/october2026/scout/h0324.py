from collections import Counter
import gmpy2
S=["999898979796969685858584848484"+"737373737373736262626262625151"+"51515140404040",
   "99989797969696948585858585858"+"585737373737373736262626262624"+"141414140404040"]
def prev_perm(a):
    i=len(a)-2
    while i>=0 and a[i]<=a[i+1]: i-=1
    if i<0: return False
    j=len(a)-1
    while a[j]>=a[i]: j-=1
    a[i],a[j]=a[j],a[i]; a[i+1:]=reversed(a[i+1:]); return True
for s in S:
    pairs=[s[i:i+2] for i in range(0,len(s),2)]
    c=Counter(s); print(len(s),'SD',all(c[p[1]]==int(p[0]) for p in pairs), sum(map(int,s))%3)
    a=sorted(pairs,reverse=True); k=0
    while True:
        n=int(''.join(a)); k+=1
        if gmpy2.is_prime(n,50): print('largest prime',n,k); break
        if not prev_perm(a): break

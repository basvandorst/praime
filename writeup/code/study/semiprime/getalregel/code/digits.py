# Y as small-integer polynomial in digits t (tens), u (ones), plus optional n term
from itertools import product
X=[15,21,39,55,57]; Y=[4,5,8,8,11]
HOLD=[(33,7),(35,6),(51,10),(65,9),(77,9),(85,11),(91,10),(95,12),(115,14),(119,12)]
def feats(n):
    t,u=n//10,n%10
    return {'1':1,'t':t,'u':u,'t2':t*t,'tu':t*u,'u2':u*u,'n':n}
names=['1','t','u','t2','tu','u2','n']
R=range(-4,5)
hits=[]
for coefs in product(R,repeat=len(names)):
    nz=sum(c!=0 for c in coefs)
    if nz>3: continue
    if all(sum(c*feats(n)[k] for c,k in zip(coefs,names))==y for n,y in zip(X,Y)):
        hits.append(coefs)
print("exact integer digit-polys with <=3 terms:",hits)
# with floor division by D
for D in range(2,13):
  for coefs in product(range(-12,13),repeat=4):  # 1,t,u,tu
    nz=sum(c!=0 for c in coefs)
    if nz>3: continue
    f=lambda n:(coefs[0]+coefs[1]*(n//10)+coefs[2]*(n%10)+coefs[3]*(n//10)*(n%10))//D
    if all(f(n)==y for n,y in zip(X,Y)):
        h=sum(f(n)==y for n,y in HOLD)
        print("floor digit:",D,coefs,"holdout",h,"/",len(HOLD))

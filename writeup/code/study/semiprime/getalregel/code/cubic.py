# floor((a3 n^3 + a2 n^2 + a1 n + a0)/D) == y for all 5 points; a0 interval intersection
X=[15,21,39,55,57]; Y=[4,5,8,8,11]
res=[]
for D in [1,2,3,4,5,6,8,9,10,12,15,16,18,20,24,25,27,30,32,36,40,45,48,50,60,64,72,75,80,90,96,100,120,128,144,150,160,180,192,200,240,256,300,320,360,400,480,500,512,600,640,720,800,900,960,1000,1024]:
  for a3 in range(-12,13):
    if a3==0: continue
    for a2 in range(-250,251):
      # a1 range from slope between points roughly; brute over a1
      lo_a1=-20000; hi_a1=20000
      # quick prune: use points 55 and 57: diff constraint
      # f(57)-f(55) in (D*(11-8)-D, D*3+D) = (2D,4D)
      c57=a3*57**3+a2*57**2; c55=a3*55**3+a2*55**2
      # 2a1 + (c57-c55) in (2D,4D) => a1 in ((2D-(c57-c55))/2, (4D-(c57-c55))/2)
      lo=(2*D-(c57-c55))//2; hi=(4*D-(c57-c55))//2+1
      for a1 in range(lo,hi+1):
        L=-10**18; H=10**18
        for n,y in zip(X,Y):
          base=a3*n**3+a2*n*n+a1*n
          # need D*y <= base+a0 < D*(y+1)
          L=max(L,D*y-base); H=min(H,D*(y+1)-1-base)
          if L>H: break
        if L<=H:
          res.append((D,a3,a2,a1,L,H))
print(len(res))
# prefer small coefficient magnitude
res.sort(key=lambda r:(abs(r[1])+abs(r[2])+abs(r[3])+abs(r[4])+r[0]))
for r in res[:40]: print(r)

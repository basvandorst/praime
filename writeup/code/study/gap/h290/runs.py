import math
# If the first sqrt(x0/M) values of t are all in S_-, then S contains ONE RUN of that length,
# and section 316's mechanism (iii) ("essentially every element of S is isolated, runs/|S|
# median 1.0000, min 0.9756") cannot hold at this piece.  Measured in both cuts.
for Y in (10**10,10**12,10**14):
    x0=math.isqrt(Y); D=x0**3; l1=round((x0**4/Y)**(1/3))
    for label,ell,M in (("C=1/2 cut",max(4,round(l1**(6/7))),max(2,round(math.sqrt(round(l1**(6/7)))))),
                        ("error-1 cut, M=4 sqrt(l)",l1,max(2,round(4*math.sqrt(l1))))):
        S=[]
        for t in range(ell):
            r=(Y*(x0*x0-x0*t+t*t))%D
            if M*r<D or M*(D-r)<D: S.append(t)
        runs=1+sum(1 for i in range(1,len(S)) if S[i]!=S[i-1]+1) if S else 0
        longest=1; cur=1
        for i in range(1,len(S)):
            cur = cur+1 if S[i]==S[i-1]+1 else 1
            longest=max(longest,cur)
        print("Y=%-16d %-26s ell=%6d M=%4d |S|=%5d runs=%4d runs/|S|=%.3f longest run=%4d  sqrt(x0/M)=%.1f"
              %(Y,label,ell,M,len(S),runs,runs/max(len(S),1),longest,math.sqrt(x0/M)))

import longrun as L, zpred, math
K={}
for line in open('/home/bas/tien-experimenten/ronde5/k_zeros/pred_14_120.txt'):
    w=line.split()
    try: K[int(w[0])]=float(w[1])
    except: pass
diffs=[]
for n in range(17,61):
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q; s2=L.sumS2(n); w=2*base*s2/(q*(N-1))
    dv=L.devV(n,min(n//2-1,12))
    diffs.append((n,dv*n*n,2*w*(K[n]-2)*n*n))
for n,a,b in diffs: print(n,"%.2f %.2f %.2f"%(a,b,a-b))
d=[a-b for n,a,b in diffs]; print("mean %.2f rms %.2f; rms dev %.2f"%(sum(d)/len(d),math.sqrt(sum(x*x for x in d)/len(d)),math.sqrt(sum(a*a for n,a,b in diffs)/len(diffs))))

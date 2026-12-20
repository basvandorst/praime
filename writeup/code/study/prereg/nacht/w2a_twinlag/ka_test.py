import math, re, glob
pred=[-0.257,-0.270,-0.102,-0.019,0.211,-0.001]
def ac(x,m):
    n=len(x); mu=sum(x)/n; v=sum((a-mu)**2 for a in x)/n
    return sum((x[i]-mu)*(x[i+m]-mu) for i in range(n-m))/n/v
kp={}
for line in open('/home/bas/tien-experimenten/ronde5/k_zeros/pred_14_120.txt'):
    L=line.split(); kp[int(L[0])]=float(L[1])
x=[kp[n] for n in range(28,121)]
r=[ac(x,m) for m in range(1,7)]
ok=sum(abs(r[i]-pred[i])<=0.37 for i in range(6))
mr=sum(r)/6; mp=sum(pred)/6
pc=sum((a-mr)*(b-mp) for a,b in zip(r,pred))/math.sqrt(sum((a-mr)**2 for a in r)*sum((b-mp)**2 for b in pred))
print('KA1 kappa_pred 28..120: r =',' '.join('%.3f'%v for v in r),'| within 0.37: %d/6, r1+r2 = %.3f'%(ok,r[0]+r[1]))
print('KA2 profile Pearson %.3f'%pc)
ks={}
for fn in glob.glob('/home/bas/tien-experimenten/ronde5/h_kr/krs_*.txt')+['/home/bas/tien-experimenten/ronde5/k_zeros/krs_28.txt']:
    for line in open(fn):
        m=re.search(r'n=(\d+) kappa_sr\(engine sumS2\)=(\S+)',line)
        if m: ks[int(m.group(1))]=float(m.group(2))
ns=sorted(ks); print('measured n:',ns)
y=[ks[n] for n in ns if 14<=n<=28]
ry=[ac(y,m) for m in (1,2,3)]
print('KA3 measured kappa_sr: r1..3 =',' '.join('%.3f'%v for v in ry),'r1+r2 = %.3f'%(ry[0]+ry[1]))

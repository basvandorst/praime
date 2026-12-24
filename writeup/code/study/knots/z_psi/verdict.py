import json, math
pred=json.load(open('pred.json')); T=json.load(open('psi_T.json'))['res']
keys=['%.4f'%(2**(j/2)) for j in range(-4,3)]
print('%7s %s %9s %9s %9s %6s'%('lam','cc','pred','meas','comb_se','pull'))
n2=n3=n5=0; rows=[]
for k in keys:
    for cc in ('11','55','15'):
        m,sp=pred['%s_%s'%(k,cc)]; v,st=T[k][cc]; se=math.sqrt(sp*sp+st*st); pull=(v-m)/se
        n2+=abs(pull)>2; n3+=abs(pull)>3; n5+=abs(pull)>5
        print('%7s %s %+9.3f %+9.3f %9.3f %+6.2f'%(k,cc,m,v,se,pull))
print('(A) beyond 2 s.e.: %d of 21; beyond 3: %d; beyond 5: %d'%(n2,n3,n5))
def d(k): a,sa=T[k]['11']; b,sb=T[k]['55']; return a-b, math.sqrt(sa*sa+sb*sb)
for k in ['1.4142','2.0000']:
    x,s=d(k); print('(B1) lam %s: Psi11-Psi55 = %+.3f +- %.3f -> %s'%(k,x,s,'pass' if abs(x)<2*s else 'FAIL'))
for k,lo,hi in [('1.0000',-5.5,-1.5),('0.5000',4,11),('0.2500',-10,-4)]:
    x,s=d(k); print('(B2) lam %s: Psi11-Psi55 = %+.3f +- %.3f, registered range [%g,%g] -> %s'%(k,x,s,lo,hi,'pass' if lo<=x<=hi else 'FAIL'))
signs={'0.2500':1,'0.3536':1,'0.5000':-1,'0.7071':-1,'1.0000':-1,'2.0000':1}
for k,sg in signs.items():
    v,s=T[k]['15']; print('(B3) lam %s: Psi15 = %+.3f +- %.3f, registered sign %+d -> %s'%(k,v,s,sg,'pass' if v*sg>0 else 'FAIL'))
N1=json.load(open('psi_T.json'))['N1']; N5=json.load(open('psi_T.json'))['N5']; Nu=N1+N5
k='2.0000'; w=(N1*(N1-1)*T[k]['11'][0]+N5*(N5-1)*T[k]['55'][0]+2*N1*N5*T[k]['15'][0])/(Nu*(Nu-1))
print('(C) lam 2: pooled %.4f vs weighted mean %.4f -> %s'%(T[k]['pooled14'],w,'pass' if abs(w-T[k]['pooled14'])<1e-3 else 'FAIL'))

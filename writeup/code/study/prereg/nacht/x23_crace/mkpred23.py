import math,json,sys,datetime
exec(open('tab15.py').read())
C={'Q0':2310,'lam':1.0,'K':1.8246993251660262,'a2':1.2085420693742845,'b2':27.694758897343146,'B2':48.303310830749524,'c02':2.81683716561643,'sig_dev2':0.001776010289256257,'train_rms_ab2':0.0016613055044455494}
C4P_TRUE=0.307494878758893163971500197690
names=['M_const','M_ab2','M_B2','M_c02','M_ab_x5']
cf=[lambda x:3.0,lambda x:C['a2']+C['b2']/math.log(x),lambda x:C['B2']/math.log(x),lambda x:C['c02'],lambda x:1.3203388914270233+25.13633931694903/math.log(x)]
x=int(sys.argv[1])
h=rd(f'hl/hl17_{x}.txt');D=diag_th(x)
eps=C4P_TRUE/h['C4p']-1
t3=h['n3x2_hl']/D;t4=(h['d4cf_est']+eps*(h['d4cf_est']+h['sumS2W2']))/D;w1=2*h['sumS2W']/D;smc=h['d4cf_se']/D
m0=1+t3+t4
s=math.sqrt(C['sig_dev2']**2+smc**2+(abs(m0+3*w1-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
s_raw=math.sqrt(0.0045**2+smc**2+(abs(m0+3*w1-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
p={'x':x,'registered':datetime.datetime.utcnow().strftime('%Y-%m-%d %H:%M:%S UTC'),'constants':C,'eps_c4p':eps,'t3':t3,'t4':t4,'w1':w1,'m0':m0,'smc':smc,'sigma':s,'sigma_raw':s_raw,'models':names,'kappa':[m0+f(x)*w1 for f in cf],'c':[f(x) for f in cf]}
json.dump(p,open(f'PRED_{x}.json','w'),indent=1)
print(json.dumps(p))

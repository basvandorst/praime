import math,json,sys,datetime,warnings
warnings.filterwarnings("ignore")
exec(open('ana.py').read().replace('print(f"','0 and print(f"'))
tr=list(rows)
SIG_DEV=0.0045
def wls(basis):
    n=len(basis(tr[0][0]))
    M=[[0]*n for _ in range(n)];b=[0]*n
    for x,k,t3,t4,se,w1,m0,c,sc,_,_ in tr:
        s2=SIG_DEV**2+se**2+(6.5/math.sqrt(x))**2;y=k-m0;f=[g*w1 for g in basis(x)]
        for i in range(n):
            b[i]+=f[i]*y/s2
            for j in range(n):M[i][j]+=f[i]*f[j]/s2
    if n==1:return [b[0]/M[0][0]]
    det=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    return [(M[1][1]*b[0]-M[0][1]*b[1])/det,(-M[1][0]*b[0]+M[0][0]*b[1])/det]
B=wls(lambda x:[1/math.log(x)])[0]
a,bb=wls(lambda x:[1.0,1/math.log(x)])
c0=wls(lambda x:[1.0])[0]
names=['M_const','M_B','M_ab','M_c0']
cf=[lambda x:3.0,lambda x:B/math.log(x),lambda x:a+bb/math.log(x),lambda x:c0]
if sys.argv[1]=='constants':
    print(json.dumps({'B':B,'a':a,'b':bb,'c0':c0,'sig_dev':SIG_DEV}));sys.exit()
x=int(sys.argv[1])
h=rd(f'hl/hl{x}.txt');D=diag_th(x)
t3=h['n3x2_hl']/D;t4=h['d4_est']/D;w1=2*h['sumS2W']/D;smc=h['d4_se']/D
m0=1+t3+t4
s=math.sqrt(SIG_DEV**2+smc**2+(abs(m0+3*w1-1)*5e-4)**2+(6.5/math.sqrt(x))**2)
p={'x':x,'registered':datetime.datetime.utcnow().strftime('%Y-%m-%d %H:%M:%S UTC'),'t3':t3,'t4':t4,'w1':w1,'m0':m0,'smc':smc,'sigma':s,'models':names,'kappa':[m0+f(x)*w1 for f in cf],'c':[f(x) for f in cf]}
json.dump(p,open(f'PRED_{x}.json','w'),indent=1)
print(json.dumps(p))

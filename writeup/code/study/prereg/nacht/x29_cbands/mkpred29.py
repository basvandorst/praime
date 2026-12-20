import math,json,sys,datetime
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/x29_cbands')
exec(open('/home/bas/tien-experimenten/nacht/x29_cbands/tab15.py').read())
from ana29 import rdall,C4P_TRUE
from bands import BANDS,FINE,dshares
C=json.load(open('REGCONST_x29.json'))
x=int(sys.argv[1])
h=rdall(f'fresh/hl{x}.txt');Dt=diag_th(x);eps=C4P_TRUE/h['C4p']-1
ds=dshares(x)
def band(a,b):
    d4=sum(h['band'][j][1] for j in range(a,b));se=math.sqrt(sum(h['band'][j][2]**2 for j in range(a,b)))
    s2w2=sum(h['band'][j][5] for j in range(a,b))
    t4=(d4+eps*(d4+s2w2))/Dt
    t3=sum(h['band'][j][3] for j in range(a,b))/Dt
    w1=2*sum(h['band'][j][4] for j in range(a,b))/Dt
    d=sum(ds[a:b])
    return dict(d=d,t3=t3,t4=t4,se_t4=se/Dt,w1=w1,m0=d+t3+t4)
B4=[band(a,b) for a,b in BANDS];B8=[band(a,b) for a,b in FINE];TOT=band(0,32)
x2D=x*x/Dt
for i,q in enumerate(B4):
    q['clin']=C['KTH']*C['share4'][i]*x2D/q['w1']
    q['sig_kappa']=math.sqrt((C['t4_se_scale']*q['se_t4'])**2+C['sig_int_kappa']**2)
    q['sig_c']=q['sig_kappa']/q['w1']
cab2=1.2085420693742845+27.694758897343146/math.log(x)-0.4346*(1.8246993251660262-C['KTH'])
dbar=cab2-C['cref_total']
pred={k:[C['cref'][i]+dbar*v[i] for i in range(4)] for k,v in C['shapes'].items()}
out=dict(x=x,registered=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC'),eps_c4p=eps,x2D_th=x2D,bands4=B4,bands8=B8,total=TOT,
 c_Mab2_Kth=cab2,dbar_expected=dbar,expected_ccorr_by_shape=pred,
 sum_check_t4=sum(q['t4'] for q in B4)/((h['d4cf_est']+eps*(h['d4cf_est']+h['sumS2W2']))/Dt)-1)
json.dump(out,open(f'fresh/PRED_{x}.json','w'),indent=1)
print(json.dumps(out)[:2000])

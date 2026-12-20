import math,sys,os
sys.argv=[sys.argv[0]]
from known import rd,hfile
exec(open('ana.py').read().split('xs=')[0])
XS=[2**e for e in range(20,26)]+[10**7,2*10**7,3*10**7,2**26,10**8,2**27,2**28,340000000,430000000,536870912]
if os.path.exists('hl/hl300000000.txt'):XS.append(300000000)
def feats(x,deg):
    u=1/math.log(x);return [u**i for i in range(deg+1)]
def solve(A,y,w):
    n=len(A[0]);M=[[sum(w[k]*A[k][i]*A[k][j] for k in range(len(y))) for j in range(n)] for i in range(n)];b=[sum(w[k]*A[k][i]*y[k] for k in range(len(y))) for i in range(n)]
    for i in range(n):
        p=M[i][i]
        for j in range(n):M[i][j]/=p
        b[i]/=p
        for r in range(n):
            if r!=i:
                f=M[r][i]
                for j in range(n):M[r][j]-=f*M[i][j]
                b[r]-=f*b[i]
    return b,M
def fit(key,deg,sekey=None):
    A=[];y=[];w=[]
    for x in XS:
        h=rd(hfile(x));D=diag_th(x)
        A.append(feats(x,deg));y.append(h[key]/D);w.append(1/(h[sekey]/D)**2 if sekey else 1.0)
    co,Minv=solve(A,y,w)
    res=[yy-sum(c*f for c,f in zip(co,a)) for a,yy in zip(A,y)]
    return co,res,w
def predict(x,deg=3):
    out={}
    for key,se in (('n3x2_hl',None),('sumS2W',None),('d4_est','d4_se')):
        co,res,w=fit(key,deg,se)
        out[key]=sum(c*f for c,f in zip(co,feats(x,deg)))
        if se:
            chi=sum(r*r*ww for r,ww in zip(res,w));out['chi2_t4']=chi;out['n']=len(res)
            out['res']=res
    return out
if __name__=='__main__':
    for deg in (2,3,4):
        co,res,w=fit('d4_est',deg,'d4_se')
        chi=sum(r*r*ww for r,ww in zip(res,w))
        print('deg',deg,'T4 chi2',round(chi,2),'n',len(res),'max|res|',max(abs(r) for r in res))
        co,res,w=fit('n3x2_hl',deg);print('   T3 max|res|',max(abs(r) for r in res));co,res,w=fit('sumS2W',deg);print('   S2W/D max|res|',max(abs(r) for r in res))

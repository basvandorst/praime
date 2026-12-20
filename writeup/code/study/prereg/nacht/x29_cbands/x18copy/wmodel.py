import math
G=0.5772156649015329;b=(G+math.log(2*math.pi))/2
def xlogx(s):return s*math.log(s) if s>0 else 0.0
def J(t,H):
    if H<=0:return 0.0
    return (xlogx(t+H)-(t+H))-(xlogx(t)-t)-(xlogx(H)-H)
def W_pos(a,c):
    if c<a:a,c=c,a
    H=c-a
    return max(0.0,b*H-0.5*J(a,H))
def W_unif(a,c):
    return b*(c-a)**2
def W_origin(a,c):
    a,c=min(a,c),max(a,c)
    return b*(c-a) if a==0 else 0.0
def I(th,W):
    w=1-th;h=th
    return 2*W(0,w)+2*W(h,1)+2*(W(0,1)-W(0,h)-W(w,1)+W(min(h,w),max(h,w)))
def cval(W,n=20000):
    return sum(I((j+0.5)/n,W) for j in range(n))/n
if __name__=='__main__':
    print('uniform',cval(W_unif),8*b/3)
    print('origin',cval(W_origin),2*b)
    print('positive part',cval(W_pos))

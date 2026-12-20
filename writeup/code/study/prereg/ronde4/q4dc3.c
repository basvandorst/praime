#include <stdio.h>
#include <math.h>
#include "q4dpoly.h"
static long double irrcountl(int d){
  long double s=0;
  for(int e=1;e<=d;e++){
    if(d%e) continue;
    int mu=1,x=e;
    for(int q=2;q*q<=x;q++){ if(x%q) continue; x/=q; if(x%q==0){mu=0;break;} mu=-mu; }
    if(mu && x>1) mu=-mu;
    if(!mu) continue;
    s += (long double)mu*powl(2.0L,(long double)(d/e));
  }
  return s/(long double)d;
}
int main(void){
  long double a=0,b=0;
  for(int d=3; d<=400; d++){
    long double q=powl(2.0L,(long double)d);
    long double I=irrcountl(d);
    long double t1 = I*logl((q-4.0L)*q*q*q/powl(q-1.0L,4.0L));
    long double t2 = I*log1pl((-6.0L*q*q+4.0L*q-1.0L)/powl(q-1.0L,4.0L));
    a+=t1; b+=t2;
    if(d<=12 || d%20==0) printf("d=%3d I=%.6Lg  old=%.12Lg new=%.12Lg  cumold=%.15Lg cumnew=%.15Lg\n", d, I, t1, t2, a, b);
  }
  printf("C3old=%.20Lg C3new=%.20Lg\n", expl(a), expl(b));
  return 0;
}

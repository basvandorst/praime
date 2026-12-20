#include "f2common.h"
int main(){
 long double ls=logl(4.0L), lc=0;
 for(int d=2; d<=120; d++){ long double q=powl(2.0L,d); long double I=0;
   for(int e=1;e<=d;e++) if(d%e==0){ int m=d/e,mu=1,x=m; for(int p=2;p<=x;p++){ if(x%p==0){ x/=p; if(x%p==0){mu=0;break;} mu=-mu; } } I+=mu*powl(2.0L,e); }
   I/=d; ls+=I*(log1pl(-2/q)-2*log1pl(-1/q)); if(d>=3) lc+=I*(log1pl(-4/q)-4*log1pl(-1/q)); }
 printf("S0 %.18Lf C3 %.18Lf\n",expl(ls),expl(lc)); return 0; }

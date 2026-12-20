// R7 constants + integrals, R10 Goldbach counts vs Hardy-Littlewood.
// gcc -O3 -o hl hl.c -lm ; ./hl
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define M 10000000
static unsigned char c[M+1];
static double simpson(double(*f)(double,double),double a,double b,double n,int k){double h=(b-a)/k,s=f(a,n)+f(b,n);for(int i=1;i<k;i++)s+=f(a+i*h,n)*(i%2?4:2);return s*h/3;}
static double f4(double t,double n){(void)n;double l=log(t);return 1/(l*l*l*l);}
static double fg(double t,double n){return 1/(log(t)*log(n-t));}
static double li4(double x){ // integral 2..x of 1/ln^4 t, piecewise on a log grid
  double s=0,a=2;while(a<x){double b=a*1.5<x?a*1.5:x;s+=simpson(f4,a,b,0,2000);a=b;}return s;}
int main(void){
  for(long i=2;(long)i*i<=M;i++)if(!c[i])for(long j=i*i;j<=M;j+=i)c[j]=1;
  // C4 = 27/2 * prod_{p>=5} (1-4/p)/(1-1/p)^4, summed as log1p
  double L=0,L2=0;for(long p=5;p<=M;p++)if(!c[p]){L+=log1p(-4.0/p)-4*log1p(-1.0/p);}
  for(long p=3;p<=M;p++)if(!c[p]){L2+=log1p(-1.0/((double)(p-1)*(p-1)));}
  double C4=13.5*exp(L),C2=exp(L2);
  printf("C4 %.10f C2 %.10f\n",C4,C2);
  double xs[3]={1e8,1e9,1e10};
  for(int i=0;i<3;i++)printf("HL4 %.0f %.3f\n",xs[i],C4*li4(xs[i]));
  // R10
  long lo=500000,hi=1000000,step=500;int cnt=0;double s=0,s2=0,mn=9,mx=0;
  for(long n=lo;n<=hi;n+=step){long r=0;for(long p=2;p<=n-2;p++)if(!c[p]&&!c[n-p])r++;
    double S=1;long m=n;while(m%2==0)m/=2;for(long q=3;q*q<=m;q+=2)if(m%q==0){S*=(q-1.0)/(q-2.0);while(m%q==0)m/=q;}if(m>1)S*=(m-1.0)/(m-2.0);
    double I=simpson(fg,2,n-2,n,20000),hl=2*C2*S*I,ratio=r/hl;cnt++;s+=ratio;s2+=ratio*ratio;if(ratio<mn)mn=ratio;if(ratio>mx)mx=ratio;}
  double mean=s/cnt,sd=sqrt(s2/cnt-mean*mean);
  printf("R10 n=%d mean=%.5f sd=%.5f min=%.5f max=%.5f\n",cnt,mean,sd,mn,mx);
  return 0;}

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
/* U(h) = sum_{0<d1<d2<h} (h-d2) S3(0,d1,d2), T(h) = sum_{0<d<h} (h-d) S(d), exact singular series (primes only) */
int main(int argc,char**argv){
  int H=atoi(argv[1]); int nh=argc-2; int hs[64]; for(int i=0;i<nh;i++) hs[i]=atoi(argv[2+i]);
  int np=0; int *pr=malloc(4*(H+10)); char *cm=calloc(H+2,1);
  for(int i=2;i<=H;i++){ if(!cm[i]){ pr[np++]=i; for(long j=(long)i*i;j<=H;j+=i) cm[j]=1; } }
  /* constants: C3 = prod_{p} (1-3/p)/(1-1/p)^3 over p>3 ; handle p=2,3 by residue rules. C2 twin */
  int LIM=20000000; char *s=calloc(LIM+1,1); long double lC3=0,lC2=0;
  for(long i=2;i<=LIM;i++){ if(!s[i]){ for(long j=i*i;j<=LIM;j+=i) s[j]=1; long double p=i; if(i>3) lC3+=log1pl((-3*p+1)/((p-1)*(p-1)*(p-1))); /* (1-3/p)/(1-1/p)^3 = p^2(p-3)/(p-1)^3 = 1 + (-3p+1)/(p-1)^3 */
      if(i>2) lC2+=log1pl(-1.0L/((p-1)*(p-1))); } }
  long double C3=expl(lC3), C2=expl(lC2);
  /* local ratio tables for p>3, p<=H: nu=1: (1-1/p)/(1-3/p) = (p-1)/(p-3); nu=2: (p-2)/(p-3) */
  /* S3(0,d1,d2): p=2: need d1,d2 even: factor (1-1/2)/(1/8)=4 ; p=3: nu=1: (2/3)/(8/27)=9/4 ; nu=2: (1/3)/(8/27)=9/8 ; nu=3: 0 */
  /* pair structure: g1[d] = prod_{p|d,p>3} (p-2)/(p-3)  (for each of d1,d2,d2-d1 divisible by p singly), both: (p-1)/(p-3) instead of ((p-2)/(p-3))^3 */
  double *g1=malloc(8*(H+1)); for(int d=0;d<=H;d++) g1[d]=1.0;
  for(int k=0;k<np;k++){ int p=pr[k]; if(p<=3) continue; double f=(double)(p-2)/(p-3); for(int d=p;d<=H;d+=p) g1[d]*=f; }
  /* correction when p | gcd(d1,d2): multiply by c_p = [(p-1)/(p-3)] / [(p-2)/(p-3)]^3 ; gc[g] = prod_{p|g,p>3} c_p */
  double *gc=malloc(8*(H+1)); for(int d=0;d<=H;d++) gc[d]=1.0;
  for(int k=0;k<np;k++){ int p=pr[k]; if(p<=3) continue; double a=(double)(p-2)/(p-3); double c=((double)(p-1)/(p-3))/(a*a*a); for(int d=p;d<=H;d+=p) gc[d]*=c; }
  int *gcdrow=malloc(4*(H+1));
  long double *Ucum=calloc(H+2,sizeof(long double)); /* A0[d2] = sum_{d1<d2} S3(0,d1,d2) */
  double *row=malloc(8*(H+1));
  for(int d2=2;d2<H;d2+=2){ long double acc=0; 
    for(int d1=2;d1<d2;d1+=2){ int e=d2-d1; int r1=d1%3,r2=d2%3; double f3; if(r1==0&&r2==0) f3=2.25; else if(r1==0||r2==0||r1==r2) f3=1.125; else continue;
      int a=d1,b=d2; while(b){ int t=a%b; a=b; b=t; } 
      acc+=4.0*f3*g1[d1]*g1[d2]*g1[e]*gc[a]; }
    Ucum[d2]=acc*C3; }
  for(int i=0;i<nh;i++){ int h=hs[i]; long double U=0,T=0; for(int d2=2;d2<h;d2++) U+=(long double)(h-d2)*Ucum[d2];
    for(int d=2;d<h;d+=2){ long double S=2*C2; int x=d; while(x%2==0) x/=2; for(int k=1;k<np&&pr[k]*pr[k]<=x;k++){ int p=pr[k]; if(x%p==0){ S*=(long double)(p-1)/(p-2); while(x%p==0) x/=p; } } if(x>1) S*=(long double)(x-1)/(x-2); T+=(long double)(h-d)*S; }
    printf("h %d U %.12Lf T %.12Lf C3 %.12Lf C2 %.12Lf\n",h,U,T,C3,C2); }
  return 0; }

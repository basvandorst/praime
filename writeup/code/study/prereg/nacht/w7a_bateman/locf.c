#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
static int deg(u64 a){return a?63-__builtin_clzll(a):-1;}
static u64 pmod(u64 a,u64 b){int db=deg(b);int da=deg(a);while(da>=db){a^=b<<(da-db);da=deg(a);}return a;}
static u64 mulmod(u64 a,u64 b,u64 p){u64 r=0;int d=deg(p);while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a>>d&1)a^=p;}return r;}
static u64 gcd(u64 a,u64 b){while(b){u64 t=pmod(a,b);a=b;b=t;}return a;}
static int irreducible(u64 f){
  int n=deg(f);u64 h=2;
  for(int d=1;2*d<=n;d++){h=mulmod(h,h,f);if(deg(gcd(h^2,f))>0)return 0;}
  return 1;
}
int main(int argc,char**argv){
  int D=atoi(argv[1]);int k=argc-3;u64 c[16];
  for(int i=0;i<=k;i++)c[i]=strtoull(argv[2+i],0,16);
  double logC=0;
  for(int d=1;d<=D;d++){
    double ld=0;long sw=0,np=0;
    for(u64 P=1ULL<<d;P<(2ULL<<d);P++){
      if(!irreducible(P))continue;
      np++;
      u64 cc[16];for(int i=0;i<=k;i++)cc[i]=pmod(c[i],P);
      long w=0;
      for(u64 r=0;r<(1ULL<<d);r++){u64 v=cc[k];for(int i=k-1;i>=0;i--)v=mulmod(v,r,P)^cc[i];if(!v)w++;}
      sw+=w;
      double q=ldexp(1.0,d);
      ld+=log((1-w/q)/(1-1/q));
    }
    logC+=ld;
    printf("d=%d nP=%ld sum_omega=%ld contrib=%.6e C_cum=%.6f\n",d,np,sw,ld,exp(logC));
  }
  return 0;
}

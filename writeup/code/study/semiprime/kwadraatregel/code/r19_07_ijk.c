// IJking stapkosten (ns/stap) voor idee 7: proefdeling (64-bit %), rho/Brent (128-bit mulmod), Lehman-stap (isqrt-toets)
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static u64 mulmod(u64 a,u64 b,u64 m){return (u64)((u128)a*b%m);}
static u64 gcd(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static u64 isqrt64(u64 n){u64 r=(u64)sqrtl((long double)n);while(r*r>n)r--;while((r+1)*(r+1)<=n)r++;return r;}
int main(int argc,char**argv){
  u64 m=strtoull(argv[1],0,10); // D-regime semipriem
  // proefdeling door oneven getallen
  double t=now(); u64 d=3, steps=0; while(d*d<=m){steps++; if(m%d==0)break; d+=2;} double td=now()-t;
  printf("proefdeling: %llu stappen, %.3f s, %.2f ns/stap, p=%llu\n",(unsigned long long)steps,td,1e9*td/steps,(unsigned long long)d);
  // rho/Brent
  t=now(); u64 x=2,y=2,g=1,c=1,q=1,ys=0,r=1; steps=0;
  // Brent met batch-ggd
  y=2; r=1; q=1; g=1;
  do{ x=y; for(u64 i=0;i<r;i++){y=(mulmod(y,y,m)+c)%m; steps++;}
      u64 k=0; do{ ys=y; u64 lim=(r-k<128?r-k:128); for(u64 i=0;i<lim;i++){y=(mulmod(y,y,m)+c)%m; steps++; u64 diff=x>y?x-y:y-x; q=mulmod(q,diff,m);} g=gcd(q,m); k+=lim;}while(k<r&&g==1); r*=2; }while(g==1);
  if(g==m){ do{ ys=(mulmod(ys,ys,m)+c)%m; steps++; u64 diff=x>ys?x-ys:ys-x; g=gcd(diff,m);}while(g==1);}
  double tr=now()-t; printf("rho/Brent: %llu stappen, %.4f s, %.1f ns/stap, factor %llu, sqrt(pi p/2)=%.0f\n",(unsigned long long)steps,tr,1e9*tr/steps,(unsigned long long)g,sqrt(M_PI*g/2.0));
  // Lehman-achtige stap: isqrt-toets per k
  t=now(); steps=0; u64 hits=0; for(u64 k=1;k<=2000000;k++){ u64 a=isqrt64(4*k*m)+1; u64 v=a*a-4*k*m; u64 b=isqrt64(v); if(b*b==v)hits++; steps++;} double tl=now()-t;
  printf("isqrt-toets (Lehman/hyperbool-stap): %llu stappen, %.3f s, %.1f ns/stap (hits %llu)\n",(unsigned long long)steps,tl,1e9*tl/steps,(unsigned long long)hits);
  return 0;}

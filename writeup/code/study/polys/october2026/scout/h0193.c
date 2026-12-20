#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
static u64 rv(u64 x){u64 r=0;while(x){r=r*10+x%10;x/=10;}return r;}
static u64 gcd(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
int main(int c,char**v){u64 m=atoll(v[1]),X=atoll(v[2]);u64 D[64];int nd=0;for(u64 d=1;d<=m;d++)if(m%d==0)D[nd++]=d;
 u64 S=0;for(int i=0;i<nd;i++)S+=rv(D[i]);
 for(u64 x=2;x<=X;x++){if(gcd(x,m)!=1)continue;u64 t=S;for(int i=0;i<nd-1;i++)t+=rv(D[i]*x);if(t==rv(m*x))printf("%llu %llu\n",x,m*x);}
 return 0;}

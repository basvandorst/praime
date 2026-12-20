#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
static int deg(u64 a){return a?63-__builtin_clzll(a):-1;}
static u64 mul(u64 a,u64 b){u64 r=0;while(b){if(b&1)r^=a;a<<=1;b>>=1;}return r;}
int main(){int MAXD=24;u64 N=1ULL<<(MAXD+1);unsigned char*isc=calloc(N,1);
 for(u64 p=2;p<N;p++){if(isc[p])continue;int dp=deg(p);if(2*dp>MAXD)continue;for(u64 q=2;q<(1ULL<<(MAXD-dp+1));q++)isc[mul(p,q)]=1;}
 for(int n=1;n<=MAXD;n++){long c[8]={0};for(u64 f=1ULL<<n;f<(2ULL<<n);f++)if(!isc[f])c[f&7]++;
  printf("%d",n);for(int a=1;a<8;a+=2)printf(" %ld",c[a]);printf("\n");}}

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int c,char**v){long N=atol(v[1]);uint32_t*ph=malloc((N+2)*4);uint64_t*sg=calloc(N+2,8);
for(long i=0;i<=N+1;i++)ph[i]=i;
for(long i=2;i<=N+1;i++)if(ph[i]==i)for(long j=i;j<=N+1;j+=i)ph[j]-=ph[j]/i;
for(long i=1;i<=N+1;i++)for(long j=i;j<=N+1;j+=i)sg[j]+=i;
for(long x=2;x<=N;x++){if((uint64_t)ph[x]+sg[x+1]==3*(uint64_t)x)printf("517 %ld prime=%d\n",x,ph[x]==x-1);}
/* 533: phi(sigma(n^2)) needs big values; 542: sigma(n)=q^k */
for(long n=2;n<=N;n++){uint64_t s=sg[n];if(s%2==0)continue;
 for(uint64_t q=3;q*q<=s;q+=2){if(s%q==0){uint64_t t=s;while(t%q==0)t/=q;if(t==1)printf("542 %ld sigma=%lu q=%lu\n",n,s,q);break;}}}
return 0;}

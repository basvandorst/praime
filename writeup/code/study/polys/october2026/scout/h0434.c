#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned long long u64;
u64 sig(u64 n){u64 r=1;for(u64 p=2;p*p<=n;p++){if(n%p==0){u64 t=1,q=1;while(n%p==0){n/=p;q*=p;t+=q;}r*=t;}}if(n>1)r*=n+1;return r;}
int main(int c,char**v){u64 N=atoll(v[1]);uint32_t*s=calloc(N+1,4);
for(u64 d=1;d<=N;d++)for(u64 m=d;m<=N;m+=d)s[m]+=d;
for(u64 x=2;x<=N;x++){u64 m=s[x];u64 sm=m<=N?s[m]:sig(m);if(sm==m+x)printf("%llu %llu\n",x,m);}
}

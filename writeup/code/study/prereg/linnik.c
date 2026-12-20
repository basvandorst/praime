#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static long gcd(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
int main(){ long M=200000000; uint8_t*c=calloc(M/2+1,1); // odd-only
  for(long i=3;i*i<=M;i+=2) if(!c[i/2]) for(long j=i*i;j<=M;j+=2*i) c[j/2]=1;
  long np=0; uint32_t*pr=malloc(4*12000000L); pr[np++]=2; for(long i=3;i<=M;i+=2) if(!c[i/2]) pr[np++]=i;
  char*seen=malloc(40000);
  for(long q=3;q<=30000;q++){
    int isp=1; for(long d=2;d*d<=q;d++) if(q%d==0){isp=0;break;}
    if(!isp && q>3000) continue;
    long phi=0; memset(seen,0,q); for(long a=1;a<q;a++) if(gcd(a,q)==1) phi++;
    long got=0, P=-1;
    for(long k=0;k<np;k++){ long p=pr[k]; long r=p%q; if(q%p==0) continue; if(!seen[r]){ seen[r]=1; if(++got==phi){P=p;break;} } }
    printf("%ld %d %ld %ld\n",q,isp,phi,P);
  } }

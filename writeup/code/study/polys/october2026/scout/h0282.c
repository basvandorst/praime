#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
  uint32_t N=atoi(argv[1]);
  uint32_t *phi=malloc(4ull*(N+1));
  for(uint32_t i=0;i<=N;i++)phi[i]=i;
  for(uint32_t i=2;i<=N;i++) if(phi[i]==i) for(uint32_t j=i;j<=N;j+=i) phi[j]-=phi[j]/i;
  for(uint32_t p=2;p<=N;p++){ if(phi[p]!=p-1) continue;
    uint64_t r=0,t=p; while(t){r=r*10+t%10;t/=10;}
    if(r==p||r>N) continue;
    if(phi[r]==p-1) printf("phi p=%u r=%llu\n",p,(unsigned long long)r);
  }
  return 0;}

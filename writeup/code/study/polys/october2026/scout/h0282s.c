#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
  uint32_t N=atoi(argv[1]);
  uint32_t *s=calloc(N+1,4); char *c=calloc(N+1,1);
  for(uint32_t i=2;i<=N;i++) if(!c[i]) for(uint64_t j=(uint64_t)i*i;j<=N;j+=i) c[j]=1;
  for(uint32_t i=1;i<=N;i++) for(uint32_t j=i;j<=N;j+=i) s[j]+=i;
  for(uint32_t p=2;p<=N;p++){ if(c[p]) continue;
    uint64_t r=0,t=p; while(t){r=r*10+t%10;t/=10;}
    if(r==p||r>N) continue;
    if(s[r]==p+1) printf("sigma p=%u r=%llu\n",p,(unsigned long long)r);
  }
  return 0;}

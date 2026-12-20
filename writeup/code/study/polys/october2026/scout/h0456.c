#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
  uint64_t M=(1ULL<<atoi(argv[1]))-1, L=M/2+1000;
  uint64_t nb=L/2+1; uint8_t *c=calloc(nb/8+1,1);
  for(uint64_t i=3;i*i<=L;i+=2) if(!(c[i/2/8]>>(i/2%8)&1)) for(uint64_t j=i*i;j<=L;j+=2*i) c[j/2/8]|=1<<(j/2%8);
  uint32_t *p=malloc(sizeof(uint32_t)*(L/10+1000)); uint64_t n=0; p[n++]=2;
  for(uint64_t i=3;i<=L;i+=2) if(!(c[i/2/8]>>(i/2%8)&1)) p[n++]=i;
  uint64_t lo=0,hi=0,S=0; long hits=0;
  while(lo<n){
    while(S<M && hi<n){ S+=p[hi++]; }
    if(S==M && hi-lo>=2){ printf("k=%lu first=%u last=%u\n",hi-lo,p[lo],p[hi-1]); hits++; }
    if(S<M) break;
    S-=p[lo++];
  }
  printf("primes=%lu hits=%ld\n",n,hits);
}

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){ long N=atol(argv[1]); uint8_t*w=calloc(N+1,1);
  for(long p=2;p<=N;p++) if(w[p]==0) for(long j=p;j<=N;j+=p) w[j]++;
  long cnt[32]={0}; for(long n=2;n<=N;n++) cnt[w[n]]++;
  for(int k=1;k<12;k++) printf("%d %ld\n",k,cnt[k]); }

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
int main(int argc,char**argv){
  u64 LIM=strtoull(argv[1],0,10);
  char*c=calloc(LIM+1,1); u64*p=malloc(sizeof(u64)*(LIM/2+10)); u64 n=0;
  for(u64 i=2;i<=LIM;i++){ if(!c[i]){p[n++]=i; for(u64 j=i*i;j<=LIM;j+=i)c[j]=1;} }
  u128*P=malloc(sizeof(u128)*(n+1)); P[0]=0; for(u64 i=0;i<n;i++)P[i+1]=P[i]+(u128)p[i]*p[i];
  long found=0;
  for(u64 b=1;b<n;b++){
    u64 cc=b+1;
    for(long a=b-1;a>=0;a--){
      u128 T=2*P[b]-P[a];
      while(cc<=n && P[cc]<T) cc++;
      if(cc>n) break;
      if(P[cc]==T){ printf("primes idx %ld..%llu = %llu..%llu ; %llu..%llu\n",a+1,(unsigned long long)b,(unsigned long long)p[a],(unsigned long long)p[b-1],(unsigned long long)p[b],(unsigned long long)p[cc-1]); found++; }
    }
  }
  fprintf(stderr,"n=%llu found=%ld\n",(unsigned long long)n,found);
}

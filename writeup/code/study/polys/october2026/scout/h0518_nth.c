#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
static int cmp(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return x<y?-1:x>y;}
int main(){uint64_t *q=malloc(8*2000000),n=0,v;while(scanf("%lu",&v)==1)q[n++]=v;qsort(q,n,8,cmp);
 if(!n)return 0;uint64_t maxn=q[n-1];double L=log((double)maxn+10);uint64_t lim=(uint64_t)(maxn*(L+log(L)))+1000;
 uint64_t sq=(uint64_t)sqrt((double)lim)+2;char*sm=calloc(sq+1,1);uint32_t*bp=malloc(4*sq);uint64_t nb=0;
 for(uint64_t i=2;i<=sq;i++)if(!sm[i]){if(i>2)bp[nb++]=i;for(uint64_t j=i*i;j<=sq;j+=i)sm[j]=1;}
 const uint64_t SEG=1<<24;char*s=malloc(SEG);uint64_t cnt=1,qi=0;while(qi<n&&q[qi]==1){printf("1 2\n");qi++;}
 for(uint64_t lo=3;lo<=lim&&qi<n;lo+=2*SEG){memset(s,1,SEG);uint64_t hi=lo+2*SEG;
  for(uint64_t k=0;k<nb;k++){uint64_t p=bp[k];if(p*p>=hi)break;uint64_t st=p*p;if(st<lo){st=((lo+p-1)/p)*p;if(st%2==0)st+=p;}
   for(uint64_t j=(st-lo)/2;j<SEG;j+=p)s[j]=0;}
  for(uint64_t j=0;j<SEG&&qi<n;j++)if(s[j]){cnt++;while(qi<n&&q[qi]==cnt){printf("%lu %lu\n",cnt,lo+2*j);qi++;}}}
 return 0;}

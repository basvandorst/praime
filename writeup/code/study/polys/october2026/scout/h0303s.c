#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int main(int argc,char**argv){
 uint64_t L=atoll(argv[1]), R=atoll(argv[2]); int NM=42;
 uint32_t sq=1; while((uint64_t)sq*sq<R)sq++;
 char *sm=calloc(sq+1,1); uint32_t *pr=malloc(4*sq); int np=0;
 for(uint32_t i=2;i<=sq;i++){ if(!sm[i]){pr[np++]=i; for(uint64_t j=(uint64_t)i*i;j<=sq;j+=i)sm[j]=1;}}
 const uint64_t SEG=1<<24; char *s=malloc(SEG);
 for(uint64_t b=L;b<R;b+=SEG){ memset(s,0,SEG);
  for(int i=0;i<np;i++){uint64_t p=pr[i]; uint64_t st=(b+p-1)/p*p; if(st<p*p)st=p*p; for(uint64_t j=st;j<b+SEG;j+=p)s[j-b]=1;}
  for(uint64_t j=0;j<SEG&&b+j<R;j++){ if(s[j]) continue; uint64_t p=b+j; if(p<3||!(p&1))continue;
   uint64_t inv2=(p+1)/2,a=3;
   for(int n=4;n<=NM;n++){ uint64_t h=(a+3); if(h>=p)h-=p; h=(h&1)? (h+p)/2 : h/2; a=h*h%p; a = a>=2? a-2 : a+p-2;
     if(a==0 && (n==33||n==36||n==41||n==42)) {printf("n=%d p=%llu\n",n,(unsigned long long)p);fflush(stdout);} }
  }}
 return 0;}

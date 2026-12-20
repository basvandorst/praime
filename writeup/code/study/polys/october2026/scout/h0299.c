#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){return (u128)a*b%m;}
static uint64_t pw(uint64_t a,uint64_t e,uint64_t m){uint64_t r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isp(uint64_t n){if(n<2)return 0;static const uint64_t sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
 uint64_t d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(int i=0;i<12;i++){uint64_t x=pw(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
int main(int argc,char**argv){
 int n=atoi(argv[1]); uint64_t m0=atoll(argv[2]), m1=atoll(argv[3]);
 uint64_t a[40]; for(int k=0;k<n;k++){a[k]=1; for(int i=0;i<k;i++)a[k]*=3; for(int i=0;i<n-k;i++)a[k]*=2;}
 int NP=0; static uint32_t pr[3000]; for(uint32_t q=5;NP<1500;q+=2){int ok=1;for(uint32_t d=3;d*d<=q;d+=2)if(q%d==0){ok=0;break;} if(ok)pr[NP++]=q;}
 static uint32_t res[1500][40];
 for(int i=0;i<NP;i++)for(int k=0;k<n;k++){uint64_t q=pr[i]; res[i][k]=pw(a[k]%q,q-2,q);} /* m ≡ a^{-1} kills */
 const uint64_t SEG=1<<22; unsigned char *s=malloc(SEG);
 for(uint64_t base=m0;base<m1;base+=SEG){
  memset(s,0,SEG);
  for(int i=0;i<NP;i++){uint64_t q=pr[i]; uint64_t bm=base%q;
   for(int k=0;k<n;k++){uint64_t r=res[i][k]; uint64_t st=(r+q-bm)%q; for(uint64_t j=st;j<SEG;j+=q)s[j]=1;}}
  for(uint64_t j=0;j<SEG && base+j<m1;j++) if(!s[j]){uint64_t m=base+j; int ok=1;
    for(int k=0;k<n;k++){ if(!isp(m*a[k]-1)){ok=0;break;} }
    if(ok){printf("m=%llu p0=%llu\n",(unsigned long long)m,(unsigned long long)(m*a[0]-1));fflush(stdout);}}
 }
 return 0;}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){ if(n<2)return 0; static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37}; for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];} u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;} for(int i=0;i<12;i++){u64 x=powmod(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
static int ndig(u64 q){int d=0;while(q){d++;q/=10;}return d;}
static u64 P10[20];
static int chain(u64 p,u64 q,int k){int d=ndig(q);for(int n=0;n<=k;n++){u64 v=p*P10[d+n]+q;if(!isprime(v))return 0;}return 1;}
int main(int argc,char**argv){
  int mode=atoi(argv[1]); int k=atoi(argv[2]); u64 S=strtoull(argv[3],0,10);
  P10[0]=1;for(int i=1;i<20;i++)P10[i]=P10[i-1]*10;
  char*sv=calloc(S+1,1); int cnt=0; u64*pr=malloc(sizeof(u64)*(S/2+10));
  for(u64 i=2;i<=S;i++){if(!sv[i]){pr[cnt++]=i;for(u64 j=i*i;j<=S;j+=i)sv[j]=1;}}
  u64 bestsum=0;
  for(int i=0;i<cnt;i++)for(int j=0;j<cnt;j++){u64 p=pr[i],q=pr[j]; if(p+q>=S)break; if(p==q&&mode==1)continue;
    if(!chain(p,q,k))continue; if(mode==1&&!chain(q,p,k))continue;
    printf("found p=%llu q=%llu sum=%llu\n",p,q,p+q); if(!bestsum||p+q<bestsum)bestsum=p+q; }
  printf("mode=%d k=%d searched sums < %llu, best=%llu\n",mode,k,S,bestsum);
}

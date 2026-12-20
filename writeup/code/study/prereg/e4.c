#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulmod(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powmod(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){ if(n<2)return 0; static const int sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==(u64)sp[i]; }
  for(u64 p=41;p<200;p+=2) if(n%p==0) return n==p;
  u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){u64 a=sp[i];u64 x=powmod(a,d,n); if(x==1||x==n-1)continue; int ok=0; for(int r=1;r<s;r++){x=mulmod(x,x,n); if(x==n-1){ok=1;break;}} if(!ok)return 0;} return 1;}
int main(int argc,char**argv){ long N=atol(argv[1]); u64 A;
  while(scanf("%lu",&A)==1){ long cnt=0; double li=0;
    for(long n=0;n<N;n++){ u64 f=(u64)n*n+n+A; if(isprime(f)) cnt++; li+=1.0/log((double)f); }
    printf("%lu %ld %.4f\n",A,cnt,li); fflush(stdout);} }

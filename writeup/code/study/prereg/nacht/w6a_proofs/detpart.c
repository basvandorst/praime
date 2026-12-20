#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static int deg(u128 a){int d=-1;while(a){a>>=1;d++;}return d;}
static u128 pmod(u128 a,u128 b){int db=deg(b);int da;while((da=deg(a))>=db)a^=b<<(da-db);return a;}
static int sqf(u128 f){u128 d=0;for(int i=1;i<128;i+=2)if((f>>i)&1)d|=(u128)1<<(i-1);u128 a=f,b=d;while(b){u128 t=pmod(a,b);a=b;b=t;}return deg(a)==0;}
int n,w;long sq,cov,dsum;int mids[16];
static int classify(){ /* returns predicted mu or 0 */
  int k=w-2;
  if(n&1){int s=n&3;for(int i=0;i<k;i++){int r=mids[i]&3;if(r&&r!=s)return 0;} return (n%8==1||n%8==7)?-1:1;}
  if(n%4==0){int so=-1;for(int i=0;i<k;i++){int e=mids[i];if(e%2==0){if(e%4)return 0;}else{if(so<0)so=e&3;else if((e&3)!=so)return 0;}} if(so<0)return 0; return (n%8==4)?-1:1;}
  int nodd=0,j=-1;for(int i=0;i<k;i++)if(mids[i]&1){nodd++;j=mids[i];}
  if(nodd!=1||((j+n/2)&3))return 0;
  for(int i=0;i<k;i++){int e=mids[i];if(e&1)continue;if(e>j){if((n-e)%8)return 0;}else if(e%8)return 0;}
  return -1;}
static void rec(int idx,int start,u128 f){
  if(idx==w-2){ if(!sqf(f))return; sq++; int p=classify(); if(p){cov++;dsum+=p;} return;}
  for(int e=start;e<n;e++){mids[idx]=e;rec(idx+1,e+1,f|((u128)1<<e));}}
int main(int argc,char**argv){int n0=atoi(argv[1]),n1=atoi(argv[2]);w=atoi(argv[3]);
  for(n=n0;n<=n1;n++){sq=cov=dsum=0;rec(0,1,((u128)1<<n)|1);printf("%d %d sqf %ld covered %ld detsum %ld\n",n,w,sq,cov,dsum);fflush(stdout);}}

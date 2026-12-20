#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powm(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){if(n<2)return 0;static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
 u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(int i=0;i<12;i++){u64 x=powm(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulm(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
int main(int argc,char**argv){
 int sg=atoi(argv[1]); int K=atoi(argv[2]); u64 X0=atoll(argv[3]), X1=atoll(argv[4]); int REP=atoi(argv[5]);
 /* x = P1 - sg ; terms x*j! + sg, j=1..K ; x multiple of step */
 u64 f[20];f[0]=1;for(int j=1;j<20;j++)f[j]=f[j-1]*j;
 int np=0; static int pr[3000]; for(int q=5;np<1200;q++){int ok=1;for(int d=2;d*d<=q;d++)if(q%d==0){ok=0;break;} if(ok)pr[np++]=q;}
 const u64 step=6; /* x = 6t */
 const int B=1<<20; static unsigned char sv[1<<20];
 long cnt[20]={0};
 for(u64 t0=X0/step; t0*step<=X1; t0+=B){
   memset(sv,0,B);
   for(int i=0;i<np;i++){u64 q=pr[i]; u64 inv6=powm(6%q,q-2,q);
     for(int j=1;j<=K && j<(int)q;j++){ /* x*j!+sg == 0 mod q -> x == -sg/j! ; t == x/6 */
       u64 fj=f[j]%q; u64 r=( (sg>0? q-1: 1) * powm(fj,q-2,q))%q; r=r*inv6%q;
       u64 s=(r + q - t0%q)%q; for(u64 k=s;k<(u64)B;k+=q) sv[k]=1; } }
   for(int k=0;k<B;k++){ if(sv[k])continue; u64 x=(t0+k)*step; if(x<X0||x>X1)continue; if(x+sg<2) continue;
     int j=1; while(j<=K+3 && isprime(x*f[j]+sg)) j++; j--; 
     if(j>=REP){cnt[j]++; printf("P1=%llu len=%d\n",(unsigned long long)(x+sg),j);} else cnt[j]++; }
 }
 for(int j=REP-2;j<=K+3;j++) if(j>=0) fprintf(stderr,"len%d: %ld\n",j,cnt[j]);
 return 0;}

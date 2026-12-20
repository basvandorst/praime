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
 int no=atoi(argv[1]); int o[20]; for(int i=0;i<no;i++) o[i]=atoi(argv[2+i]);
 u64 X0=atoll(argv[2+no]), X1=atoll(argv[3+no]);
 const u64 W=30030; int D=o[no-1];
 int pr[400],np=0; for(int q=17;q<2000;q++){int ok=1;for(int d=2;d*d<=q;d++)if(q%d==0){ok=0;break;} if(ok)pr[np++]=q;}
 const int B=1<<22; unsigned char *sv=malloc(B); long surv=0,tup=0;
 for(u64 r=1;r<W;r++){ int ok=1; for(int i=0;i<no;i++){u64 v=(r+o[i])%W; u64 a=v,b=W; while(b){u64 t=a%b;a=b;b=t;} if(a!=1){ok=0;break;}} if(!ok)continue;
  for(u64 T0=X0/W; T0*W<=X1; T0+=B){
   memset(sv,0,B);
   for(int k=0;k<np;k++){ u64 q=pr[k]; u64 wi=powm(W%q,q-2,q);
     for(int i=0;i<no;i++){ u64 need=(q - (r+o[i])%q)%q; u64 t=need*wi%q; u64 s=(t + q - T0%q)%q; for(u64 j=s;j<(u64)B;j+=q) sv[j]=1; } }
   for(int j=0;j<B;j++){ if(sv[j])continue; u64 c=(T0+j)*W+r; if(c<X0||c>X1)continue; surv++;
     int all=1; for(int i=0;i<no;i++) if(!isprime(c+o[i])){all=0;break;} if(!all)continue; tup++;
     int cons=1; for(int y=1;y<D;y++){ int inpat=0; for(int i=0;i<no;i++) if(o[i]==y) inpat=1; if(inpat) continue; if(isprime(c+y)){cons=0;break;} }
     printf("tuple c=%llu consecutive=%d\n",(unsigned long long)c,cons); fflush(stdout);
   } } }
 fprintf(stderr,"surv=%ld tuples=%ld\n",surv,tup); return 0;}

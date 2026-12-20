#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powm(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
static int isprime(u64 n){if(n<2)return 0;static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
 u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(int i=0;i<12;i++){u64 x=powm(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulm(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
static u64 gcd(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static u64 rho(u64 n){if(n%2==0)return 2;for(u64 c=1;;c++){u64 x=2,y=2,d=1;while(d==1){x=(mulm(x,x,n)+c)%n;y=(mulm(y,y,n)+c)%n;y=(mulm(y,y,n)+c)%n;d=gcd(x>y?x-y:y-x,n);}if(d!=n)return d;}}
static u64 sopf(u64 n){ /* sum prime factors with multiplicity */
 u64 s=0; for(u64 p=2;p<1000&&p*p<=n;p++){while(n%p==0){s+=p;n/=p;}}
 if(n==1)return s; if(isprime(n))return s+n;
 u64 st[64];int k=0;st[k++]=n;
 while(k){u64 m=st[--k]; if(m==1)continue; if(isprime(m)){s+=m;continue;} u64 d=rho(m); st[k++]=d; st[k++]=m/d;}
 return s;}
#define HB 22
static u64 hk[1<<HB]; static double he[1<<HB]; static uint16_t hl[1<<HB];
int main(int argc,char**argv){
 u64 M=atoll(argv[1]); u64 A=atoll(argv[2]), B=atoll(argv[3]);
 uint32_t *sp=calloc(M+1,4); /* sopfr table */
 for(u64 p=2;p<=M;p++) if(sp[p]==0){ for(u64 q=p;q<=M;q*=p){for(u64 m=q;m<=M;m+=q) sp[m]+=p; if(q>M/p)break;} }
 /* sp[n]==n iff prime */
 float *le=malloc((M+1)*4); uint16_t *ln=calloc(M+1,2);
 for(u64 n=M;n>=2;n--){
   if(sp[n]==n){le[n]=log((double)n);ln[n]=0;continue;}
   u64 m=n+sp[n];
   if(m<=M){le[n]=le[m];ln[n]=ln[m]+1;continue;}
   /* follow beyond M */
   u64 path[2000];int pl=0; u64 x=m; double E=0;int L=0;
   for(;;){ u64 h=(x*0x9E3779B97F4A7C15ULL)>>(64-HB);
     if(hk[h]==x){E=he[h];L=hl[h];break;}
     u64 s=sopf(x); if(s==x){E=log((double)x);L=0;break;}
     path[pl++]=x; x=x+s; if(pl>=1990){E=-1;break;} }
   if(E<0){le[n]=0;ln[n]=0;continue;}
   for(int i=pl-1;i>=0;i--){L++; u64 h=(path[i]*0x9E3779B97F4A7C15ULL)>>(64-HB); hk[h]=path[i];he[h]=E;hl[h]=L;}
   le[n]=E; ln[n]=L+1;
 }
 double best=0;u64 bn=0;
 for(u64 n=A;n<=B&&n<=M;n++){ if(sp[n]==n||ln[n]==0)continue; double rg=exp(le[n]-log((double)n))/ln[n]; if(rg>best){best=rg;bn=n;printf("%llu L=%d end=%.6g RG=%.4f\n",(unsigned long long)n,ln[n],exp(le[n]),rg);fflush(stdout);} }
 return 0;}

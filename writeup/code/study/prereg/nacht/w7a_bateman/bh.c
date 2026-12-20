#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
typedef unsigned __int128 u128;
static u64 spread[256];
static int deg(u64 a){return a?63-__builtin_clzll(a):-1;}
static int deg128(u128 a){u64 h=(u64)(a>>64);if(h)return 127-__builtin_clzll(h);return deg((u64)a);}
static u128 clmul(u64 a,u64 b){u128 r=0,A=a;while(b){if(b&1)r^=A;A<<=1;b>>=1;}return r;}
static u64 red(u128 x,u64 f){int n=deg(f);int d=deg128(x);while(d>=n){x^=((u128)f)<<(d-n);d=deg128(x);}return (u64)x;}
static u128 sq(u64 a){u128 r=0;for(int i=0;i<8;i++)r|=((u128)spread[(a>>(8*i))&255])<<(16*i);return r;}
static u64 pmod(u64 a,u64 b){int db=deg(b);int da=deg(a);while(da>=db){a^=b<<(da-db);da=deg(a);}return a;}
static u64 pdiv(u64 a,u64 b){u64 q=0;int db=deg(b);int da=deg(a);while(da>=db){q|=1ULL<<(da-db);a^=b<<(da-db);da=deg(a);}return q;}
static u64 gcd(u64 a,u64 b){while(b){u64 t=pmod(a,b);a=b;b=t;}return a;}
static u64 deriv(u64 a){return (a>>1)&0x5555555555555555ULL;}
static int nfactors_sqfree(u64 f){
  int k=0;u64 h=2;int d=0;
  while(deg(f)>=1){
    d++;
    if(2*d>deg(f)){k++;break;}
    h=red(sq(h),f);
    u64 g=gcd(h^2,f);
    if(deg(g)>0){k+=deg(g)/d;f=pdiv(f,g);if(deg(f)<1)break;h=pmod(h,f);}
  }
  return k;
}
static int mu(u64 f){
  if(deg(gcd(f,deriv(f)))>0)return 0;
  return (nfactors_sqfree(f)&1)?-1:1;
}
int main(int argc,char**argv){
  for(int i=0;i<256;i++){u64 r=0;for(int j=0;j<8;j++)if(i>>j&1)r|=1ULL<<(2*j);spread[i]=r;}
  if(argc>1&&!strcmp(argv[1],"valid")){
    int nmax=atoi(argv[2]);
    for(int n=1;n<=nmax;n++){long S=0,I=0,Q=0;for(u64 f=1ULL<<n;f<(2ULL<<n);f++){int m=mu(f);S+=m;Q+=(m!=0);if(m==-1&&nfactors_sqfree(f)==1)I++;}
      long pi=0;for(int d=1;d<=n;d++)if(n%d==0){int x=d,mm=1,sqf=1;for(int p=2;p<=x;p++)if(x%p==0){x/=p;mm=-mm;if(x%p==0)sqf=0;}if(sqf)pi+=mm*(1L<<(n/d));}pi/=n;
      printf("n=%d sum_mu=%ld irr=%ld pi=%ld sqfree=%ld expect_sqfree=%ld\n",n,S,I,pi,Q,n>=2?(1L<<(n-1)):2);}
    return 0;
  }
  int dump=0;if(!strcmp(argv[1],"dump")){dump=1;argv++;argc--;}
  int m=atoi(argv[1]);
  int k=argc-3;
  u64 c[16];for(int i=0;i<=k;i++)c[i]=strtoull(argv[2+i],0,16);
  static long cnt[128][64][3];
  memset(cnt,0,sizeof cnt);
  int Nmin=99,Nmax=-1;
  for(u64 low=0;low<(1ULL<<m);low++){
    u64 g=(1ULL<<m)|low;
    u128 v=c[k];
    for(int i=k-1;i>=0;i--){v=clmul((u64)v,g)^c[i];}
    if((v>>63)!=0){fprintf(stderr,"overflow\n");return 1;}
    u64 f=(u64)v;int N=deg(f);
    if(N<Nmin)Nmin=N;if(N>Nmax)Nmax=N;
    int cl=(int)(low&7)|(int)(((g>>(m-3))&7)<<3)|((__builtin_popcountll(g)&1)<<6);
    int u=mu(f);
    if(dump){int ir=(u==-1&&nfactors_sqfree(f)==1);int ee=((N&1)?-u:u);putchar(u==0?'0':(ee==1?(ir?'J':'+'):(ir?'I':'-')));continue;}
    if(u==0)continue;
    int e=((N&1)?-u:u);
    cnt[cl][N][0]++;
    if(u==-1&&nfactors_sqfree(f)==1)cnt[cl][N][1]++;
    cnt[cl][N][2]+=e;
  }
  if(dump){putchar('\n');return 0;}
  for(int cl=0;cl<128;cl++)for(int N=0;N<64;N++)if(cnt[cl][N][0])printf("C %d %d %d %ld %ld %ld\n",m,cl,N,cnt[cl][N][0],cnt[cl][N][1],cnt[cl][N][2]);
  return 0;
}

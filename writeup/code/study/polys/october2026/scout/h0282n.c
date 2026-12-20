#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef __int128 i128;
static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){return (u128)a*b%m;}
static uint64_t pw(uint64_t a,uint64_t e,uint64_t m){uint64_t r=1;a%=m;while(e){if(e&1)r=mulmod(r,a,m);a=mulmod(a,a,m);e>>=1;}return r;}
static int isp(uint64_t n){if(n<2)return 0;static const uint64_t sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
 uint64_t d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(int i=0;i<12;i++){uint64_t x=pw(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulmod(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
static uint64_t revpad(uint64_t x,int h){uint64_t r=0;for(int i=0;i<h;i++){r=r*10+x%10;x/=10;}return r;}
static uint64_t gcdu(uint64_t a,uint64_t b){while(b){uint64_t t=a%b;a=b;b=t;}return a;}
static int64_t inv(int64_t a,int64_t m){int64_t t=0,nt=1,r=m,nr=a%m;while(nr){int64_t q=r/nr,x;x=t-q*nt;t=nt;nt=x;x=r-q*nr;r=nr;nr=x;}if(t<0)t+=m;return t;}
static uint64_t phi(uint64_t m){uint64_t r=m;for(uint64_t p=2;p*p<=m;p++)if(m%p==0){while(m%p==0)m/=p;r-=r/p;}if(m>1)r-=r/m;return r;}
static uint64_t sig(uint64_t m){uint64_t r=1;for(uint64_t p=2;p*p<=m;p++)if(m%p==0){uint64_t t=1,pp=1;while(m%p==0){m/=p;pp*=p;t+=pp;}r*=t;}if(m>1)r*=m+1;return r;}
int main(int argc,char**argv){
 static long cnt,cnt2; int mode=atoi(argv[1]); int L=atoi(argv[2]); uint64_t m0=atoll(argv[3]), m1=atoll(argv[4]);
 int h=L/2, odd=L&1; uint64_t T=1; for(int i=0;i<h;i++)T*=10;
 uint64_t Hlo=T/10, Hhi=T; uint64_t U=T*(odd?10:1);
 for(uint64_t m=m0;m<=m1;m++){
  int64_t A = mode==0? phi(m): sig(m); int64_t B=m; i128 C = mode==0? (i128)m*A-m : (i128)m-(i128)m*A;
  uint64_t g=gcdu(B,T); uint64_t Tg=T/g; int64_t Binv=inv((B/g)%Tg ? (B/g)%Tg : 1, Tg); if(Tg==1)Binv=0;
  for(uint64_t H=Hlo;H<Hhi;H++){
   uint64_t rH=revpad(H,h);
   i128 X=(i128)A*rH - C; int64_t Xm = (int64_t)(X % (i128)T); if(Xm<0)Xm+=T;
   if(Xm % g) continue;
   uint64_t base = Tg>1 ? mulmod((uint64_t)(Xm/g)%Tg, Binv, Tg) : 0;
   for(uint64_t j=0;j<g;j++){ uint64_t Lo=base+j*Tg;
    uint64_t rLo=revpad(Lo,h);
    for(int d=0; d<(odd?10:1); d++){
     uint64_t n = H*U + (uint64_t)d*T + Lo;
     uint64_t r = rLo*U + (uint64_t)d*T + rH;
     if((i128)A*r - (i128)B*n != C) continue;
     if(r==n) continue; if(argc>5){cnt++; if(r%m==0 && gcdu(r/m,m)==1) cnt2++; continue;}
     if(r%m) continue; uint64_t q=r/m; if(gcdu(q,m)!=1) continue;
     if(!isp(n)||!isp(q)) continue;
     printf("mode %d m %llu p %llu rev %llu q %llu\n",mode,(unsigned long long)m,(unsigned long long)n,(unsigned long long)r,(unsigned long long)q); fflush(stdout);
    }}
  }}
 if(argc>5)printf("cnt %ld %ld\n",cnt,cnt2); return 0;}

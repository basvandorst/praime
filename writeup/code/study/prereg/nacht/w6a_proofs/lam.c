#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define MAXD 24
typedef uint64_t u64;
static signed char *lam;
static int deg(u64 a){return a?63-__builtin_clzll(a):-1;}
static u64 mul(u64 a,u64 b){u64 r=0;while(b){if(b&1)r^=a;a<<=1;b>>=1;}return r;}
static u64 pmod(u64 a,u64 b){int db=deg(b);while(deg(a)>=db)a^=b<<(deg(a)-db);return a;}
static u64 gcd(u64 a,u64 b){while(b){u64 t=pmod(a,b);a=b;b=t;}return a;}
static u64 deriv(u64 a){u64 r=0;for(int i=1;i<64;i+=2)if(a>>i&1)r|=1ULL<<(i-1);return r;}
static int sqfree(u64 f){return deg(gcd(f,deriv(f)))==0;}
static u64 compose(u64 F,u64 L){u64 r=0;for(int i=deg(F);i>=0;i--){r=mul(r,L);if(F>>i&1)r^=1;}return r;}
static long bad=0,tot=0;
static void chk(int ok,const char*tag,u64 a,u64 b){tot++;if(!ok){bad++;if(bad<20)printf("FAIL %s %llx %llx\n",tag,(unsigned long long)a,(unsigned long long)b);}}
int main(){
  u64 N=1ULL<<(MAXD+1);
  lam=calloc(N,1);
  u64 *spf=NULL;
  unsigned char *isc=calloc(N,1);
  /* composite marking by multiplication */
  for(u64 p=2;p<N;p++){ if(isc[p])continue; int dp=deg(p); if(2*dp>MAXD)continue;
    for(u64 q=2;q<(1ULL<<(MAXD-dp+1));q++){u64 m=mul(p,q); isc[m]=1;} }
  /* lambda: process in order, find a factor by trial among small irreducibles */
  lam[1]=1;
  u64 *pr=malloc(sizeof(u64)*400000);int np=0;
  for(u64 f=2;f<N;f++){
    if(!isc[f]){lam[f]=-1; if(2*deg(f)<=MAXD) pr[np++]=f; continue;}
    for(int i=0;i<np;i++){u64 p=pr[i]; if(2*deg(p)>deg(f))break; if(pmod(f,p)==0){
        u64 q=0,a=f;int dp=deg(p);while(deg(a)>=dp){int s=deg(a)-dp;q|=1ULL<<s;a^=p<<s;}
        lam[f]=-lam[q];break;}}
  }
  for(int n=1;n<=MAXD;n++){long S=0,I=0;for(u64 f=1ULL<<n;f<(2ULL<<n);f++){S+=lam[f];I+=!isc[f];}
    long e=(n%2==0)?(1L<<(n/2)):-(1L<<(n/2+1)); printf("n=%d sumlam=%ld expect=%ld irr=%ld\n",n,S,e,I);}
  long gl0=bad;
  /* GL: L = A^2 + t, A monic deg 1..5 */
  for(int da=1;da<=5;da++) for(u64 A=1ULL<<da;A<(2ULL<<da);A++){
    u64 L=mul(A,A)^2; int d=deg(L); int lL=lam[L], lL1=lam[L^1];
    for(int k=1;k*d<=MAXD;k++) for(u64 F=1ULL<<k;F<(2ULL<<k);F++){
      u64 FL=compose(F,L); int c=(F>>(k-1))&1;
      int pred=1; if((k+c)&1)pred*=lL; if(c)pred*=lL1;
      chk(lam[FL]==pred,"GL",L,F);
      chk(sqfree(FL)==sqfree(F),"SQ",L,F);
    }}
  printf("GL+SQ checks %ld fails %ld\n",tot,bad-gl0);
  /* AS2: t^k F(t+1/t) */
  long t0=tot,b0=bad;
  for(int k=1;2*k<=MAXD;k++) for(u64 F=1ULL<<k;F<(2ULL<<k);F++){
    u64 r=0; /* sum F_i t^(k-i)(t^2+1)^i */
    u64 p=1; for(int i=0;i<=k;i++){ if(F>>i&1) r^=p<<(k-i); p=mul(p,5);} 
    int j=__builtin_ctzll(F); int c=(F>>(j+1))&1; chk(lam[r]==(c?-1:1),"AS2",F,r);}
  printf("AS2 checks %ld fails %ld\n",tot-t0,bad-b0);
  /* AL: additive L deg 8,16 (all, separable or not) */
  t0=tot;b0=bad;
  for(int j=3;j<=4;j++){ int D=1<<j; for(u64 c=0;c<(1ULL<<j);c++){ u64 L=1ULL<<D; for(int i=0;i<j;i++) if(c>>i&1) L|=1ULL<<(1<<i);
    for(int k=1;k*D<=MAXD;k++) for(u64 F=1ULL<<k;F<(2ULL<<k);F++) chk(lam[compose(F,L)]==1,"AL",L,F);}}
  printf("AL checks %ld fails %ld\n",tot-t0,bad-b0);
  /* P1a, P1b, P2 on all f with f0=1 deg n<=MAXD */
  long c1=0,c2=0,c3=0; t0=tot;b0=bad;
  for(int n=3;n<=MAXD;n++) for(u64 f=(1ULL<<n)|1;f<(2ULL<<n);f+=2){
    if(!sqfree(f))continue; int mu=lam[f];
    if(n&1){ int s=n&3,ok=1; for(int e=1;e<n;e++) if(f>>e&1){int r=e&3; if(r!=0&&r!=s){ok=0;break;}}
      if(ok){c1++; int odd=(n%8==1||n%8==7); chk(mu==(odd?-1:1),"P1a",f,n);} }
    else if(n%4==0){ int ok=1,so=-1; for(int e=1;e<n;e++) if(f>>e&1){ if(e%2==0){if(e%4){ok=0;break;}} else { if(so<0)so=e&3; else if((e&3)!=so){ok=0;break;}}}
      if(ok&&so>=0){c2++; chk(mu==((n%8==4)?-1:1),"P1b",f,n);} }
    else { int nodd=0,jj=-1; for(int e=1;e<n;e++) if((f>>e&1)&&(e&1)){nodd++;jj=e;}
      if(nodd!=1)continue; if(((jj+n/2)&3)!=0)continue; int ok=1;
      for(int e=2;e<n;e+=2) if(f>>e&1){ if(e>jj){ if((n-e)%8){ok=0;break;} } else { if(e%8){ok=0;break;} } }
      if(ok){c3++; chk(mu==-1,"P2",f,n);} }
  }
  printf("P1a %ld P1b %ld P2 %ld covered squarefree, fails %ld\n",c1,c2,c3,bad-b0);
  printf("TOTAL checks %ld fails %ld\n",tot,bad);
  return 0;}

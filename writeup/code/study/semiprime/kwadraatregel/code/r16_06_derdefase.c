/* Ronde 16, idee 6: derde fase - hyperbool vs Pollard-Brent-rho vs p-1 op m = p*q (64-bit).
   Meet stappen en tijd op regimes A-D en op een raster m ~ 10^k, r = q/p; bepaalt kruising r*(m). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static u64 mulmod(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static u64 gcd(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t;} return a; }
static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0;
    for(int j=1;j<s;j++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 nextprime(u64 n){ if(n<3) return 2; n|=1; while(!isprime(n)) n+=2; return n; }

/* QR-filters */
static unsigned char q64[64],q63[63],q65[65],q11[11];
static void init_qr(){ for(int i=0;i<64;i++) q64[i*i%64]=1; for(int i=0;i<63;i++) q63[i*i%63]=1; for(int i=0;i<65;i++) q65[i*i%65]=1; for(int i=0;i<11;i++) q11[i*i%11]=1; }

/* hyperbool: f vanaf ceil(sqrt m); geeft stappen (aantal f geprobeerd), -1 bij cap */
static long long hyperbool(u64 m, long long cap, u64 *pf, u64 *pb){
  u64 s=isqrt64(m); u64 f=(s*s==m)?s:s+1; long long steps=0;
  for(;;){ steps++; u64 t=f*f-m; /* f^2 < 2^64 want m<2^62 en f ~ sqrt m + d */
    if(q64[t&63] && q63[t%63] && q65[t%65] && q11[t%11]){ u64 b=isqrt64(t); if(b*b==t){ *pf=f; *pb=b; return steps; } }
    if(steps>=cap) return -1; f++; }
}
/* Pollard-Brent rho, x^2+c, batch 128; geeft iteraties, factor in *fac; -1 bij cap */
static long long rho(u64 m, u64 c, long long cap, u64 *fac){
  u64 y=2, x=2, ys=2, q=1, g=1; long long r=1, iters=0; const int M=128;
  do{ x=y; for(long long i=0;i<r;i++){ y=(mulmod(y,y,m)+c)%m; iters++; }
      long long k=0;
      do{ ys=y; long long lim = (M < r-k)? M : r-k;
          for(long long i=0;i<lim;i++){ y=(mulmod(y,y,m)+c)%m; iters++; u64 d = x>y? x-y : y-x; q=mulmod(q,d,m); }
          g=gcd(q,m); k+=M;
      } while(k<r && g==1);
      r*=2; if(iters>cap) return -1;
  } while(g==1);
  if(g==m){ do{ ys=(mulmod(ys,ys,m)+c)%m; iters++; u64 d = x>ys? x-ys : ys-x; g=gcd(d,m);} while(g==1); }
  *fac=g; return (g==m)? -2 : iters;
}
/* p-1: E = prod l^e <= B1 */
static u64 pmin1(u64 m, u64 B1, u64 *fac){
  u64 a=3; char *sv=calloc(B1+1,1); for(u64 i=2;i<=B1;i++) if(!sv[i]){ for(u64 j=i*i;j<=B1;j+=i) sv[j]=1;
      u64 pe=i; while(pe*i<=B1) pe*=i; a=powmod(a,pe,m); }
  free(sv); u64 g=gcd(a-1,m); *fac=g; return g; }

static double t_h, t_r; /* seconden per stap */
static void regime(const char*nm,u64 p,u64 q){
  u64 m=p*q, f,b,fac; double t0,t1; long long cap=2000000000LL;
  u64 F=(p+q)/2, s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; u64 dex=F-cs+1; /* exacte stappen */
  t0=now(); long long st=hyperbool(m,cap,&f,&b); t1=now();
  printf("Regime %s: m = %llu * %llu (r = %.4g)\n", nm, p, q, (double)q/p);
  if(st>0) printf("  hyperbool: %lld stappen (exact %llu), %.4f s, f=%llu b=%llu ok=%d\n", st,dex,t1-t0,f,b,(f-b==p));
  else printf("  hyperbool: cap %lld bereikt na %.2f s; exact %llu stappen -> geschat %.3g s (ijking %.2e s/stap)\n", cap,t1-t0,dex,dex*t_h,t_h);
  long long tot=0; int ok=0; t0=now(); for(u64 c=1;c<=10;c++){ long long it=rho(m,c,100000000LL,&fac); if(it>0){ tot+=it; ok++; } } t1=now();
  printf("  rho (10 zaden): gem. %.0f iteraties (sqrt p = %.0f, verhouding %.2f), %.5f s totaal, %d/10 geslaagd\n", ok? (double)tot/ok:0.0, sqrt((double)p), ok? tot/ok/sqrt((double)p):0.0, t1-t0, ok);
  for(int i=0;i<2;i++){ u64 B1 = i? 100000:10000; t0=now(); u64 g=pmin1(m,B1,&fac); t1=now();
    printf("  p-1 (B1=%llu): %s (g=%llu), %.4f s\n", B1, (g>1&&g<m)?"gelukt":"mislukt", g, t1-t0); }
}

int main(){
  init_qr();
  /* ijking */
  u64 f,b,fac; double t0,t1;
  u64 pc=1000003ULL, qc=1000000007ULL; u64 mc=pc*qc; long long capc=200000000LL;
  t0=now(); hyperbool(mc,capc,&f,&b); t1=now(); t_h=(t1-t0)/capc;
  u64 mr=nextprime(1000000000ULL)*nextprime(2000000000ULL); long long tot=0; t0=now();
  for(u64 c=1;c<=5;c++){ long long it=rho(mr,c,50000000LL,&fac); if(it>0) tot+=it; else tot+=50000000LL; } t1=now(); t_r=(t1-t0)/tot;
  printf("IJking: hyperbool %.3g stappen/s (%.2e s/stap), rho %.3g iteraties/s (%.2e s/iter), kostverhouding tau = t_r/t_h = %.1f\n\n", 1/t_h,t_h,1/t_r,t_r,t_r/t_h);
  regime("A",31522823ULL,31722811ULL);
  regime("D",10000019ULL,100000007ULL);
  regime("B",1000003ULL,1000000007ULL);
  regime("C",1009ULL,1000000000039ULL);
  /* raster */
  printf("\nRaster: m ~ 10^k, r = q/p; stappen hyperbool d+1 (exact) en rho (gem. 8 zaden); kruising r* waar d*t_h = S_rho*t_r\n");
  double rs[]={1.001,1.002,1.003,1.005,1.007,1.01,1.015,1.02,1.03,1.05,1.07,1.1,1.15,1.2,1.3,1.5,1.7,2,2.5,3,4,5,6,8};
  int nr=sizeof(rs)/sizeof(rs[0]);
  double logm[20], logrs[20]; int nk=0; double csum=0; int cn=0;
  for(int k=10;k<=18;k++){
    double prev_ratio=-1, prev_r=0, rstar=-1; double rho_sum=0; int rho_n=0;
    for(int i=0;i<nr;i++){ double r=rs[i]; u64 p=nextprime((u64)(sqrt(pow(10.0,k)/r))); u64 q=nextprime((u64)(r*p)); if(q==p) q=nextprime(p+1);
      u64 m=p*q; u64 F=(p+q)/2, s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; double d=(double)(F-cs+1);
      long long st=0; int ok=0; for(u64 c=1;c<=8;c++){ long long it=rho(m,c,20000000LL,&fac); if(it>0){st+=it;ok++;} }
      double S=ok? (double)st/ok : 1e18; rho_sum+=S/sqrt((double)p); rho_n++;
      double ratio = d*t_h/(S*t_r); /* <1: hyperbool wint */
      if(prev_ratio>0 && prev_ratio<1 && ratio>=1 && rstar<0){ /* interpoleer in log(r-1) vs log ratio */
        double x0=log(prev_r-1), x1=log(r-1), y0=log(prev_ratio), y1=log(ratio); rstar = 1+exp(x0 + (0-y0)*(x1-x0)/(y1-y0)); }
      prev_ratio=ratio; prev_r=r;
    }
    double C = (rstar-1)*pow(10.0,k/8.0);
    printf("  k=%2d: r* = %.4f, r*-1 = %.4f, C = (r*-1)*m^(1/8) = %.3f, rho-iteraties/sqrt(p) gem. %.2f\n", k, rstar, rstar-1, C, rho_sum/rho_n);
    csum+=rho_sum/rho_n; cn++;
    if(rstar>1 && k>=12){ logm[nk]=k*log(10.0); logrs[nk]=log(rstar-1); nk++; }
  }
  /* kleinste-kwadraten helling */
  double sx=0,sy=0,sxx=0,sxy=0; for(int i=0;i<nk;i++){ sx+=logm[i]; sy+=logrs[i]; sxx+=logm[i]*logm[i]; sxy+=logm[i]*logrs[i]; }
  double slope=(nk*sxy-sx*sy)/(nk*sxx-sx*sx), icpt=(sy-slope*sx)/nk;
  double tau=t_r/t_h; 
  printf("Fit (k>=12) log(r*-1) = a + s*log m: s = %.4f (wet: -1/8 = -0.125), C_fit = e^a = %.3f\n", slope, exp(icpt));
  double cm=csum/cn; printf("Theorie: d = p(r-1)^2/(8 sqrt r) hyperboolstappen, rho = c*sqrt(p), kruising (r-1)^2 = 8 c tau sqrt(r)/sqrt(p) => r-1 = sqrt(8 c tau) r^(3/8) m^(-1/8); gemeten c = %.2f, tau = %.1f: C_theorie = sqrt(8 c tau) = %.2f (x r^(3/8) = 1.03..1.10 voor r* = 1.1..1.3)\n", cm, tau, sqrt(8*cm*tau));
  /* directe tijdmeting ter controle bij k=14, r net onder en boven r* */
  printf("\nDirecte tijdmeting (k=14, 20 herhalingen):\n");
  double rt[]={1.02,1.05,1.1,1.2,1.3,1.4,1.6,2.0};
  for(int i=0;i<8;i++){ double r=rt[i]; u64 p=nextprime((u64)(sqrt(1e14/r))); u64 q=nextprime((u64)(r*p)); u64 m=p*q;
    t0=now(); for(int j=0;j<20;j++) hyperbool(m,2000000000LL,&f,&b); t1=now(); double th=(t1-t0)/20;
    t0=now(); for(int j=0;j<20;j++) rho(m,1+j,100000000LL,&fac); t1=now(); double tr=(t1-t0)/20;
    printf("  r=%.2f: hyperbool %.6f s, rho %.6f s -> %s\n", r, th, tr, th<tr?"hyperbool wint":"rho wint"); }
  return 0;
}

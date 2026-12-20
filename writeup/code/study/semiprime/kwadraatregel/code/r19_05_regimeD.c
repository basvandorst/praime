/* Ronde 19, idee 5: regime D en RSA-formaat in seconden. m = p*q (64-bit, m ~ 1e15), theta-raster van A via D en B naar C.
   Methoden: hyperbool met QR-zeef (mod 64,63,65,11), Pollard-Brent-rho, Hart one-line (Lehman-familie), proefdeling met 2-3-5-wiel.
   Per methode: exacte/gemeten stappen, seconden (herhaald tot >= 0,05 s), cap 1 s. Alles bekende technieken; nieuw is de kostenkaart over theta. */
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
static u64 isqrt128(u128 n){ u64 r=(u64)sqrtl((long double)n); while((u128)r*r>n) r--; while((u128)(r+1)*(r+1)<=n) r++; return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0;
    for(int j=1;j<s;j++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 nextprime(u64 n){ if(n<3) return 2; n|=1; while(!isprime(n)) n+=2; return n; }
static unsigned char q64[64],q63[63],q65[65],q11[11];
static void init_qr(){ for(int i=0;i<64;i++) q64[i*i%64]=1; for(int i=0;i<63;i++) q63[i*i%63]=1; for(int i=0;i<65;i++) q65[i*i%65]=1; for(int i=0;i<11;i++) q11[i*i%11]=1; }
static int issq(u64 t){ if(!(q64[t&63]&&q63[t%63]&&q65[t%65]&&q11[t%11])) return 0; u64 b=isqrt64(t); return b*b==t; }
/* hyperbool: stappen = aantal f; -1 bij cap */
static long long hyperbool(u64 m, long long cap, u64 *pf){
  u64 s=isqrt64(m); u64 f=(s*s==m)?s:s+1; long long steps=0;
  for(;;){ steps++; u64 t=f*f-m; if(issq(t)){ *pf=f; return steps; } if(steps>=cap) return -1; f++; } }
/* rho Brent */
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
  *fac=g; return (g==m)? -2 : iters; }
/* Hart one-line: k = 1..cap: s = ceil sqrt(k m); t = s^2 - k m kwadraat? -> gcd(s - sqrt t, m). stappen = k */
static long long hart(u64 m, long long cap, u64 *fac){
  for(long long k=1;k<=cap;k++){ u128 km=(u128)k*m; u64 s=isqrt128(km); if((u128)s*s<km) s++; u128 t=(u128)s*s-km;
    if(t>>64) continue; u64 tt=(u64)t; if(issq(tt)){ u64 r=isqrt64(tt); u64 g=gcd(s>r? s-r : r-s, m); if(g>1&&g<m){ *fac=g; return k; } } }
  return -1; }
/* proefdeling met 2-3-5-wiel (kandidaten 7,11,13,17,19,23,29,31 mod 30): stappen = aantal delingen */
static long long proef(u64 m, long long cap, u64 *fac){
  static const int inc[8]={4,2,4,2,4,6,2,6}; u64 d=7; int i=0; long long steps=0;
  if(m%3==0){*fac=3;return 1;} if(m%5==0){*fac=5;return 1;}
  while(d*d<=m){ steps++; if(m%d==0){ *fac=d; return steps; } d+=inc[i]; i=(i+1)&7; if(steps>=cap) return -1; }
  return steps; }
/* tijdmeting: herhaal tot >= 0,05 s */
typedef long long (*meth)(u64, long long, u64*);
static double tijd(meth f, u64 m, long long cap, long long *steps, u64 *fac){
  double t0=now(); int reps=0; long long st=0; u64 fc=0;
  do{ st=f(m,cap,&fc); reps++; } while(now()-t0<0.05 && st>0 && reps<100000);
  double t=(now()-t0)/reps; *steps=st; *fac=fc; return t; }
static long long hyp_w(u64 m,long long cap,u64*fac){ u64 f; long long s=hyperbool(m,cap,&f); if(s>0){ u64 b=isqrt64(f*f-m); *fac=f-b; } return s; }
static long long rho_w(u64 m,long long cap,u64*fac){ long long best=-1; for(u64 c=1;c<=3;c++){ long long it=rho(m,c,cap,fac); if(it>0) return it; } return best; }

int main(){
  init_qr();
  printf("=== Deel 1: sqrt n = m ~ 1e15, theta-raster r = q/p; stappen en seconden per methode (5 getallen per r, gemiddeld); caps: hyperbool 1e9, Hart 2e7, proef 1e9, rho 3e7 stappen; q/p met jitter zodat Hart niet via een kleine breuk k = uv wint (5 getallen per r, exact r: Hart k = 8, 5, 40, 120, 400 bij r = 2, 5, 10, 30, 100)\n");
  printf("    regimes benchmark30: A r~1,006 (b~1e5), D r=10, B r=1000, C r~1e9\n");
  double rs[]={1.0001,1.001,1.006,1.02,1.1,1.3,2,5,10,30,100,1000,1e4,1e5,1e6,1e9}; int nr=sizeof(rs)/sizeof(rs[0]);
  const char* nm[4]={"hyperbool","rho","Hart","proef"}; meth fs[4]={hyp_w,rho_w,hart,proef}; long long caps[4]={1000000000LL,30000000LL,20000000LL,1000000000LL};
  printf("%-9s %-8s | %-22s | %-22s | %-22s | %-22s | winnaar\n","r","theta","hyperbool st / s","rho st / s","Hart st / s","proef st / s");
  for(int i=0;i<nr;i++){ double r=rs[i]; double sst[4]={0,0,0,0}, tt[4]={0,0,0,0}; int ok[4]={0,0,0,0}; int n=3;
    for(int j=0;j<n;j++){ double rj = (r<1.1)? 1+(r-1)*(1+0.37*j) : r*(1+0.0731*(j+1));   /* jitter: q/p geen eenvoudige breuk (anders vindt Hart k = uv direct, ronde 17.3) */
      u64 p=nextprime((u64)(sqrt(1e15/rj))+(u64)j*1000+j*j*7); u64 q=nextprime((u64)(rj*p)+(u64)j*977); if(q==p) q=nextprime(p+1); u64 m=p*q;
      for(int k=0;k<4;k++){ long long st; u64 fac; double t=tijd(fs[k],m,caps[k],&st,&fac);
        if(st>0 && (fac==p||fac==q)){ sst[k]+=st; tt[k]+=t; ok[k]++; } else if(st>0){ /* fout */ } } }
    int win=-1; double best=1e9; for(int k=0;k<4;k++){ if(ok[k]==n && tt[k]/n<best){ best=tt[k]/n; win=k; } }
    printf("%-9.4g %-8.3f |", r, 0.5*log(r));
    for(int k=0;k<4;k++){ if(ok[k]==n) printf(" %9.3g %10.2e  |", sst[k]/n, tt[k]/n); else printf(" %9s %10s  |", "cap", ok[k]? "deels":"-"); }
    printf(" %s\n", win>=0? nm[win]:"-"); }
  /* ijking stapkosten */
  printf("\n=== Stapkosten (ns per stap), ijking op m ~ 1e15:\n");
  { u64 p=nextprime(1000003ULL), q=nextprime(1000000007ULL); u64 m=p*q; long long st; u64 fac; double t;
    t=tijd(hyp_w,m,2000000000LL,&st,&fac); printf("  hyperbool: %lld stappen in %.4f s = %.2f ns/stap\n", st, t, 1e9*t/st);
    u64 pr=nextprime(1000000000ULL), qr=nextprime(2000000000ULL); u64 mr=pr*qr; double t0=now(); long long tot=0; for(u64 c=1;c<=5;c++){ long long it=rho(mr,c,50000000LL,&fac); tot+= it>0? it:50000000LL; } t=now()-t0; printf("  rho: %.2f ns/iteratie\n", 1e9*t/tot);
    u64 ph=nextprime(31622776ULL), qh=nextprime(31622776ULL*3); u64 mh=ph*qh; t=tijd(hart,mh,500000000LL,&st,&fac); printf("  Hart: %lld stappen in %.4f s = %.2f ns/stap (k tot %lld)\n", st, t, 1e9*t/st, st);
    u64 pp=nextprime(30000000ULL), qp=nextprime(33000000ULL); u64 mp=pp*qp; t=tijd(proef,mp,1000000000LL,&st,&fac); printf("  proefdeling (wiel 30): %lld delingen in %.4f s = %.2f ns/deling\n", st, t, 1e9*t/st); }
  return 0; }

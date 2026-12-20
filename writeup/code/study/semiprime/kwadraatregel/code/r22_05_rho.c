/* Ronde 22, idee 5: rho sneller in regime D (p ~ 1e7..2.6e7, q ~ 10 p, n ~ 1e15..1e16, 64-bit Montgomery).
   Varianten: (a) Brent batch 64 (ronde 21.3), (b) batch 256, (c) twee verweven ketens (c = 1 en 3) in een lus, (d) p-1 voorloop (B1) + rho terugval.
   Dickman-kans voor de p-1-gladheid numeriek. Alle methoden bekend (Brent 1980, Pollard 1974, Montgomery 1985); nieuw is de meting.
   gcc -O2 -o code/r22_05_rho code/r22_05_rho.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static u64 mulmod(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; } u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 nextprime(u64 n){ n|=1; while(!isprime(n)) n+=2; return n; }
static u64 gcd(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static u64 N, Ninv, R1;
static inline u64 mmul(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*Ninv; u128 mN=(u128)m*N; u64 lo=(u64)t; u64 c=(lo+(u64)mN)<lo; u64 r=(u64)(t>>64)+(u64)(mN>>64)+c; return r>=N? r-N : r; }
static inline u64 madd(u64 a,u64 b){ u64 s=a+b; if(s>=N||s<a) s-=N; return s; }
static inline u64 msub(u64 a,u64 b){ return a>=b? a-b : a+(N-b); }
static u64 to_mont(u64 x){ return (u64)((((u128)(x%N))<<64)%N); }
static u64 from_mont(u64 x){ return mmul(x,1); }
static void mont_init(u64 n){ N=n; u64 inv=1; for(int i=0;i<7;i++) inv*=2-N*inv; Ninv=(u64)0-inv; R1=((u128)1<<64)%N; }
static unsigned char *sv; static void zeef(int n){ sv=calloc(n+1,1); for(int i=2;i<=n;i++) sv[i]=1; for(int i=2;(long)i*i<=n;i++) if(sv[i]) for(int j=i*i;j<=n;j+=i) sv[j]=0; }
/* (a)/(b): Brent-rho met batch m */
static long rho(u64 n, u64 c, long cap, int m, u64 *fac){
  mont_init(n); u64 cm=to_mont(c); u64 y=to_mont(2), x=y, ys=y, q=R1, g=1; long r=1, it=0;
  do{ x=y; for(long i=0;i<r;i++) y=madd(mmul(y,y),cm); long k=0;
    do{ ys=y; long lim=(m<r-k)?m:(r-k); for(long i=0;i<lim;i++){ y=madd(mmul(y,y),cm); q=mmul(q, x>y?x-y:y-x); } it+=lim; g=gcd(from_mont(q),n); k+=m; } while(k<r && g==1);
    r*=2; if(it>cap) return -1; } while(g==1);
  if(g==n){ do{ ys=madd(mmul(ys,ys),cm); g=gcd(from_mont(x>ys?x-ys:ys-x),n); it++; } while(g==1); }
  if(g==n||g==1) return -1; *fac=g; return it;
}
/* (c): twee verweven ketens c1, c2; elke keten eigen Brent-toestand, zelfde r-schema; stop zodra een keten een factor vindt. Telt iteraties per keten. */
static long rho2(u64 n, long cap, u64 *fac){
  mont_init(n); u64 c1=to_mont(1), c2=to_mont(3); const int m=128;
  u64 y1=to_mont(2), y2=to_mont(5), x1=y1, x2=y2, q1=R1, q2=R1, ys1=y1, ys2=y2; long r=1, it=0;
  for(;;){ x1=y1; x2=y2;
    for(long i=0;i<r;i++){ y1=madd(mmul(y1,y1),c1); y2=madd(mmul(y2,y2),c2); }
    long k=0;
    while(k<r){ ys1=y1; ys2=y2; long lim=(m<r-k)?m:(r-k);
      for(long i=0;i<lim;i++){ y1=madd(mmul(y1,y1),c1); y2=madd(mmul(y2,y2),c2); q1=mmul(q1, x1>y1?x1-y1:y1-x1); q2=mmul(q2, x2>y2?x2-y2:y2-x2); }
      it+=lim; k+=m;
      u64 g1=gcd(from_mont(q1),n), g2=gcd(from_mont(q2),n);
      if(g1>1&&g1<n){ *fac=g1; return it; } if(g2>1&&g2<n){ *fac=g2; return it; }
      if(g1==n){ u64 g=1; do{ ys1=madd(mmul(ys1,ys1),c1); g=gcd(from_mont(x1>ys1?x1-ys1:ys1-x1),n); it++; } while(g==1); if(g<n){ *fac=g; return it; } q1=R1; }
      if(g2==n){ u64 g=1; do{ ys2=madd(mmul(ys2,ys2),c2); g=gcd(from_mont(x2>ys2?x2-ys2:ys2-x2),n); it++; } while(g==1); if(g<n){ *fac=g; return it; } q2=R1; }
    }
    r*=2; if(it>cap) return -1; }
}
/* (d): p-1 stage 1 met B1, grondtal 3, ggd aan het eind; geeft factor of 0; telt mulmods */
static long pm1(u64 n, u64 B1, u64 *fac){
  mont_init(n); u64 a=to_mont(3); long muls=0;
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; u64 r=R1, base=a, e=pe; while(e){ if(e&1) r=mmul(r,base); base=mmul(base,base); e>>=1; muls+=2; } a=r; }
  u64 g=gcd(from_mont(msub(a,R1)),n); *fac=(g>1&&g<n)? g:0; return muls;
}
/* Dickman rho via rho(u) = (1/u) int_{u-1}^{u} rho(t) dt op een raster */
#define DH 0.001
static double *drho; static int dn;
static void dickman_init(double umax){ dn=(int)(umax/DH)+2; drho=malloc(sizeof(double)*dn); for(int i=0;i<dn;i++){ double u=i*DH; if(u<=1) drho[i]=1; else if(u<=2) drho[i]=1-log(u); else { /* trapezium over [u-1,u] */ int i0=i-(int)(1/DH); double s=0; for(int j=i0;j<i;j++) s+=0.5*(drho[j]+drho[j+1])*DH; drho[i]=s/u; } } }
static double dickman(double u){ if(u<=1) return 1; int i=(int)(u/DH); if(i>=dn-1) return 0; return drho[i]; }
static u64 rng_s=0x9E3779B97F4A7C15ULL; static u64 rnd(){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }
int main(){
  zeef(200000); dickman_init(12);
  const int K=200; u64 P[K], Qv[K], Nn[K];
  for(int i=0;i<K;i++){ u64 p=nextprime(10000000ULL + rnd()%16000000ULL); double jit=1+0.3*(double)(rnd()%1000)/1000.0; u64 q=nextprime((u64)(10.0*p*jit)); P[i]=p; Qv[i]=q; Nn[i]=p*q; }
  printf("# Ronde 22 idee 5: rho sneller in regime D; %d getallen n = p q met p in [1e7, 2.6e7] priem, q = nextprime(10 p (1+jitter)), n ~ 1e15..1e16; 64-bit Montgomery, 1 kern naast de nice-10 RSA-100-run\n", K);
  printf("# tijden: gemiddelde over de %d getallen, elk gemeten als beste van 3 herhalingen; iteraties per getal; ns/iteratie = tijd / iteraties\n\n", K);
  u64 fac; double tt; long it;
  int ms[2]={64,256};
  for(int v=0;v<2;v++){ double tsum=0; long isum=0; int ok=0;
    for(int i=0;i<K;i++){ double best=1e9; long bi=0; for(int rep=0;rep<3;rep++){ double t0=now(); it=rho(Nn[i],1,2000000000L,ms[v],&fac); if(it<0) it=rho(Nn[i],3,2000000000L,ms[v],&fac); double t=now()-t0; if(t<best){best=t; bi=it;} } tsum+=best; isum+=bi; if(fac==P[i]||fac==Qv[i]) ok++; }
    printf("rho Brent batch %3d (c = 1, dan 3): %3d/%d ok, %.1f us per getal, %.0f iteraties (%.2f sqrt p), %.2f ns/iteratie\n", ms[v], ok, K, 1e6*tsum/K, (double)isum/K, (double)isum/K/sqrt(1.5e7), 1e9*tsum/isum);
  }
  { double tsum=0; long isum=0; int ok=0;
    for(int i=0;i<K;i++){ double best=1e9; long bi=0; for(int rep=0;rep<3;rep++){ double t0=now(); it=rho2(Nn[i],2000000000L,&fac); double t=now()-t0; if(t<best){best=t; bi=it;} } tsum+=best; isum+=bi; if(fac==P[i]||fac==Qv[i]) ok++; }
    printf("rho twee verweven ketens (c = 1 en 3, batch 128): %3d/%d ok, %.1f us per getal, %.0f iteraties per keten (%.2f sqrt p), %.2f ns per iteratie-paar = %.2f ns per keteniteratie\n", ok, K, 1e6*tsum/K, (double)isum/K, (double)isum/K/sqrt(1.5e7), 1e9*tsum/isum, 0.5e9*tsum/isum);
  }
  /* referentie rho-tijd per getal voor de terugval */
  double trho[K]; for(int i=0;i<K;i++){ double best=1e9; for(int rep=0;rep<3;rep++){ double t0=now(); it=rho(Nn[i],1,2000000000L,64,&fac); if(it<0) it=rho(Nn[i],3,2000000000L,64,&fac); double t=now()-t0; if(t<best) best=t; } trho[i]=best; }
  double trho_avg=0; for(int i=0;i<K;i++) trho_avg+=trho[i]; trho_avg/=K;
  printf("\np-1 voorloop (stage 1, grondtal 3) + rho-terugval; Dickman: P(slaagt) = 1 - (1-rho(ln p/ln B1))(1-rho(ln q/ln B1)) (gladheid van p-1 resp. q-1, zonder de factor-2-correctie)\n");
  printf("%-7s %-9s %-7s %-10s %-10s %-12s %-12s %-12s\n","B1","mulmods","ok","t_pm1 us","P gemeten","P Dickman","verwacht us","Dickman us");
  u64 B1s[]={100,200,300,500,700,1000,1500,2000,3000,5000,10000}; double bestE=1e9; u64 bestB=0;
  for(int b=0;b<11;b++){ u64 B1=B1s[b]; double tsum=0; int ok=0; long msum=0; double exp_meas=0, pd=0;
    for(int i=0;i<K;i++){ double best=1e9; long mm=0; for(int rep=0;rep<3;rep++){ double t0=now(); mm=pm1(Nn[i],B1,&fac); double t=now()-t0; if(t<best) best=t; } tsum+=best; msum+=mm; if(fac){ ok++; exp_meas+=best; } else exp_meas+=best+trho[i];
      double up=log((double)P[i])/log((double)B1), uq=log((double)Qv[i])/log((double)B1); pd+=1-(1-dickman(up))*(1-dickman(uq)); }
    pd/=K; double E=exp_meas/K; double Ed=tsum/K + (1-pd)*trho_avg; if(E<bestE){bestE=E; bestB=B1;}
    printf("%-7llu %-9ld %3d/%-3d %-10.2f %-10.3f %-12.3f %-12.2f %-12.2f\n",(unsigned long long)B1,msum/K,ok,K,1e6*tsum/K,(double)ok/K,pd,1e6*E,1e6*Ed);
  }
  printf("\nrho alleen (batch 64): %.2f us; beste voorloop B1 = %llu met verwacht %.2f us (%.1f %% winst)\n", 1e6*trho_avg, (unsigned long long)bestB, 1e6*bestE, 100*(1-bestE/trho_avg));
  { /* combinatie: p-1 (B1 = 700) + twee verweven ketens als terugval */
    double trho2[K]; for(int i=0;i<K;i++){ double best=1e9; for(int rep=0;rep<3;rep++){ double t0=now(); it=rho2(Nn[i],2000000000L,&fac); double t=now()-t0; if(t<best) best=t; } trho2[i]=best; }
    double E=0, t2=0; for(int i=0;i<K;i++){ double t0=now(); long mm=pm1(Nn[i],700,&fac); double t=now()-t0; (void)mm; E+= fac? t : t+trho2[i]; t2+=trho2[i]; }
    printf("combinatie p-1 (B1 = 700) + twee verweven ketens: verwacht %.2f us tegen rho alleen %.2f us: factor %.2f (twee ketens alleen: %.2f us)\n", 1e6*E/K, 1e6*trho_avg, trho_avg/(E/K), 1e6*t2/K);
  }
  printf("Theorie p-1: kosten ~ 1,44 B1 mulmods (hier gemeten), slaagkans Dickman rho(u) met u = ln p / ln B1; de factor 2 in p-1 (altijd even) en kleine-priem-correcties maken de echte kans iets hoger dan de kale Dickman-waarde.\n");
  return 0;
}

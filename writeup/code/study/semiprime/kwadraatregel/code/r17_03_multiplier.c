/* Ronde 17, idee 3: multiplier-hyperbool (Hart OLF, Lehman) naast k=1-hyperbool en rho.
   s^2 - k m = t^2 => ggd(s-t, m). Meet stappen/tijd op regimes A-D, raster m~10^k x r, en optimale k voor de 7 rijen. */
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
static int is_sq128(u128 t, u64 *rt){ u64 lo=(u64)t; if(!(q64[lo&63]&&q63[(u64)(t%63)]&&q65[(u64)(t%65)]&&q11[(u64)(t%11)])) return 0; u64 r=isqrt128(t); if((u128)r*r==t){ *rt=r; return 1;} return 0; }

/* k=1 hyperbool */
static long long hyperbool(u64 m, long long cap, u64 *pf, u64 *pb){
  u64 s=isqrt64(m); u64 f=(s*s==m)?s:s+1; long long steps=0;
  for(;;){ steps++; u64 t=f*f-m; u64 b;
    if(is_sq128(t,&b)){ *pf=f; *pb=b; return steps; }
    if(steps>=cap) return -1; f++; }
}
/* Hart OLF: k=1,2,...: s=ceil(sqrt(k m)), t=s^2-km kwadraat? -> ggd(s-t,m) */
static long long hart(u64 m, long long cap, u64 *fac){
  for(long long k=1;k<=cap;k++){ u128 km=(u128)m*k; u64 s=isqrt128(km); if((u128)s*s<km) s++; u128 t=(u128)s*s-km; u64 r;
    if(is_sq128(t,&r)){ u64 g=gcd(s>r? s-r : r-s, m); if(g>1&&g<m){ *fac=g; return k; } } }
  return -1;
}
/* Lehman: proefdeling tot m^(1/3), dan k<=m^(1/3), a in [ceil(sqrt(4km)), sqrt(4km)+m^(1/6)/(4 sqrt k)] ; stappen = delingen + a-tests */
static long long lehman(u64 m, u64 *fac, long long *trial){
  u64 c=(u64)cbrtl((long double)m); while((u128)c*c*c<m) c++; while((u128)(c-1)*(c-1)*(c-1)>=m) c--; /* c = ceil(m^(1/3)) */
  long long steps=0; *trial=0;
  for(u64 d=2; d<=c; d++){ steps++; (*trial)++; if(m%d==0){ *fac=d; return steps; } }
  double m16=pow((double)m,1.0/6.0);
  for(u64 k=1;k<=c;k++){ u128 fkm=(u128)4*k*m; u64 a=isqrt128(fkm); if((u128)a*a<fkm) a++; u64 amax=(u64)(sqrtl((long double)fkm)+m16/(4.0*sqrt((double)k)))+1;
    for(; a<=amax; a++){ steps++; u128 t=(u128)a*a-fkm; u64 r; if(is_sq128(t,&r)){ u64 g=gcd(a>r?a-r:r-a, m); if(g>1&&g<m){ *fac=g; return steps; } } } }
  *fac=0; return -steps;
}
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
static double rho_avg(u64 m, int seeds, long long cap){ long long tot=0; int ok=0; u64 fac; for(u64 c=1;c<=(u64)seeds;c++){ long long it=rho(m,c,cap,&fac); if(it>0){tot+=it;ok++;} } return ok? (double)tot/ok : (double)cap; }
/* diagnostiek: beste multiplier k<=K: d'_k = (k p + q) - ceil(sqrt(4 k m)) (a-versie), met k=1 geeft 2*d (f-stappen) */
static long long dprime(u64 p,u64 q,u64 k){ u128 fkm=(u128)4*k*p*q; u64 a=isqrt128(fkm); if((u128)a*a<fkm) a++; return (long long)((u128)k*p+q - a); }

/* ontbind Hart-k als u*v (of 4uv) met u/v zo dicht mogelijk bij r */
static void uv_van_k(long long k, double r, long long *pu, long long *pv){ long long bu=0,bv=1; double best=1e300; long long kk[2]={k, (k%4==0)?k/4:0};
  for(int i=0;i<2;i++){ long long K=kk[i]; if(!K) continue; for(long long v=1; v*v<=K; v++) if(K%v==0){ long long u=K/v; double e=fabs((double)u/v-r); if(e<best){best=e;bu=u;bv=v;} } }
  *pu=bu; *pv=bv; }
int main(){
  init_qr(); u64 fac,f,b; double t0,t1;
  /* ijking */
  u64 mi=1000003ULL*1000000007ULL; t0=now(); long long st=hyperbool(mi,600000000LL,&f,&b); t1=now(); double th=(t1-t0)/st;
  t0=now(); long long hk=hart(mi,20000000LL,&fac); t1=now(); double tk=(t1-t0)/(hk>0?hk:20000000LL);
  t0=now(); double ri=0; for(int j=0;j<5;j++) ri+=rho_avg(mi,4,50000000LL); t1=now(); double tr=(t1-t0)/(ri);
  printf("IJking (m=%llu): hyperbool %.2e s/stap, Hart %.2e s/k, rho %.2e s/iter\n\n", mi, th, tk, tr);
  struct { const char*nm; u64 p,q; } R[]={{"A",31522823ULL,31722811ULL},{"D",10000019ULL,100000007ULL},{"B",1000003ULL,1000000007ULL},{"C",1009ULL,1000000000039ULL}};
  printf("Regimes: stappen en tijd per methode\n");
  for(int i=0;i<4;i++){ u64 p=R[i].p,q=R[i].q,m=p*q; double r=(double)q/p;
    u64 F=(p+q)/2, s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; long long dex=F-cs+1;
    printf("Regime %s: m = %llu x %llu, r = %.4g, m^(1/3) = %.3g, sqrt p = %.3g\n", R[i].nm,p,q,r,cbrt((double)m),sqrt((double)p));
    t0=now(); st=hyperbool(m,300000000LL,&f,&b); t1=now();
    if(st>0) printf("  hyperbool k=1: %lld stappen, %.4f s\n", st, t1-t0); else printf("  hyperbool k=1: %lld stappen (exact, cap), geschat %.0f s\n", dex, dex*th);
    t0=now(); hk=hart(m,50000000LL,&fac); t1=now();
    if(hk>0) printf("  Hart OLF: k = %lld, factor %llu ok=%d, %.5f s\n", hk, fac, fac==p||fac==q, t1-t0); else printf("  Hart OLF: geen succes binnen 5e7 k (%.2f s)\n", t1-t0);
    long long tri; t0=now(); long long ls=lehman(m,&fac,&tri); t1=now();
    printf("  Lehman: %lld stappen (waarvan %lld proefdelingen), factor %llu ok=%d, %.5f s\n", ls<0?-ls:ls, tri, fac, fac==p||fac==q, t1-t0);
    t0=now(); double ra=rho_avg(m,8,100000000LL); t1=now(); printf("  rho: gem. %.0f iteraties (8 zaden), %.5f s per zaad\n", ra, (t1-t0)/8);
    long long best=dprime(p,q,1); u64 bk=1; for(u64 k=2;k<=100000;k++){ long long d=dprime(p,q,k); if(d<best){best=d;bk=k;} }
    printf("  beste multiplier k<=1e5: k = %llu, a-stappen d' = %lld (k=1: %lld); k=round(r)=%llu geeft d' = %lld\n", bk, best, dprime(p,q,1), (u64)llround(r), dprime(p,q,(u64)llround(r)>0?(u64)llround(r):1));
  }
  /* raster */
  printf("\nRaster: m ~ 10^k, r = q/p. Kolommen: hyperbool-stappen (exact d+1), Hart-k, Lehman-stappen, rho-iteraties; winnaar op tijd (ijking)\n");
  double rs[]={1.001,1.01,1.1,2,10,100,10000};
  for(int k=10;k<=18;k++){ printf(" m~1e%d:\n",k);
    for(int j=0;j<7;j++){ double r=rs[j]; double m0=pow(10.0,k); u64 p=nextprime((u64)sqrt(m0/r)); u64 q=nextprime((u64)(r*p)+1); if(q<=p) q=nextprime(p+1); u64 m=p*q;
      u64 F=(p+q)/2, s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; long long dex=F-cs+1;
      t0=now(); long long hk2=hart(m,20000000LL,&fac); t1=now(); double thart=t1-t0; if(hk2<0) hk2=20000000LL;
      long long tri; t0=now(); long long ls=lehman(m,&fac,&tri); t1=now(); double tleh=t1-t0; if(ls<0) ls=-ls;
      t0=now(); double ra=rho_avg(m,6,20000000LL); t1=now(); double trho=(t1-t0)/6;
      double thyp=dex*th; const char*w="hyperbool"; double best=thyp;
      if(thart<best){best=thart;w="Hart";} if(tleh<best){best=tleh;w="Lehman";} if(trho<best){best=trho;w="rho";}
      long long u=0,v=0; if(hk2<20000000LL) uv_van_k(hk2,(double)q/p,&u,&v);
      printf("  r=%-7g p=%-10llu hyp %.3g | Hart %-9lld (u/v=%lld/%lld) | Lehman %-9lld | rho %-9.0f -> %s (%.2g s)\n", r, p, (double)dex, hk2, u, v, ls, ra, w, best);
    } }
  /* raster met 'irrationale' r: generieke Diophantische kwaliteit */
  printf("\nRaster met niet-ronde r (generiek): Hart-k = u*v of 4uv met u/v ~ q/p; vergelijk met 1.6 m^(1/3) en rho\n");
  double ri2[]={1.0137,1.4142,2.7183,7.3891,31.4159};
  for(int k=10;k<=18;k+=2){ printf(" m~1e%d (1.6 m^(1/3) = %.3g):\n",k,1.6*pow(10.0,k/3.0));
    for(int j=0;j<5;j++){ double r=ri2[j]; double m0=pow(10.0,k); u64 p=nextprime((u64)sqrt(m0/r)); u64 q=nextprime((u64)(r*p)+1); u64 m=p*q; double rr=(double)q/p;
      u64 F=(p+q)/2, s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; long long dex=F-cs+1;
      t0=now(); long long hk2=hart(m,30000000LL,&fac); t1=now(); double thart=t1-t0; long long u=0,v=0; if(hk2>0) uv_van_k(hk2,rr,&u,&v); else hk2=30000000LL;
      long long tri; t0=now(); long long ls=lehman(m,&fac,&tri); t1=now(); double tleh=t1-t0; if(ls<0) ls=-ls;
      t0=now(); double ra=rho_avg(m,6,20000000LL); t1=now(); double trho=(t1-t0)/6;
      double thyp=dex*th; const char*w="hyperbool"; double best=thyp; if(thart<best){best=thart;w="Hart";} if(tleh<best){best=tleh;w="Lehman";} if(trho<best){best=trho;w="rho";}
      printf("  r=%-8.4f hyp %.3g | Hart k=%-9lld (u/v=%lld/%lld, |u/v-r|=%.2e) | Lehman %-8lld | rho %-7.0f -> %s\n", rr, (double)dex, hk2, u, v, (u? fabs((double)u/v-rr):0.0), ls, ra, w);
    } }
  /* puzzelrijen */
  printf("\nPuzzelrijen: d (k=1, f-stappen) en beste k<=1000 voor a-stappen d'_k = kp+q-ceil(sqrt(4km))\n");
  u64 P[]={3,3,3,5,7,5,11}, Q[]={5,7,13,13,13,23,19};
  for(int i=0;i<7;i++){ u64 p=P[i],q=Q[i],m=p*q; u64 F=(p+q)/2, s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; long long d=F-cs;
    long long best=dprime(p,q,1); u64 bk=1; int nz=0; for(u64 k=1;k<=1000;k++){ long long dd=dprime(p,q,k); if(dd==0) nz++; if(dd<best){best=dd;bk=k;} }
    printf("  n=%llu (%llux%llu): d = %lld, d'_1 = %lld, beste k = %llu (d' = %lld), aantal k<=1000 met d'=0: %d\n", m*m,p,q,d,dprime(p,q,1),bk,best,nz); }
  return 0;
}

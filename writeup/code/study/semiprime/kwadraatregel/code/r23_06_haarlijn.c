/* Ronde 23, idee 6: de haarlijn van de hyperbool. Exacte kruising hyperbool (QR-zeef, 64/128-bit) tegen de beste rho (ronde 22.5: p-1 (B1=700) + twee
   verweven Brent-ketens, 64-bit Montgomery; 128-bit: Brent batch 128) als functie van m = 10^12 .. 10^18 (64-bit) en 10^20, 10^30 (128-bit).
   Per m: t_stap hyperbool, t_rho, d* = t_rho / t_stap, r* uit a* = ceil(sqrt m) + d* (cosh-formule), controle door een semipriem met r ~ r* echt te meten.
   Daarna: hoeveel semipriemen pq <= X vallen in de haarlijn d <= K m^(1/4) (exact tot 10^9 plus Hardy-Littlewood-som).
   Alle methoden bekend (Fermat, Pollard-Brent, Montgomery, HL); nieuw is de exacte kruising met de snelste implementaties en de telling.
   gcc -O2 -o code/r23_06_haarlijn code/r23_06_haarlijn.c -lm */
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
static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
static u64 isqrt128(u128 n){ u64 r=(u64)sqrtl((long double)n); while((u128)r*r>n) r--; while((u128)(r+1)*(r+1)<=n) r++; return r; }
static unsigned char q64[64],q63[63],q65[65],q11[11];
static void init_qr(){ for(int i=0;i<64;i++) q64[i*i%64]=1; for(int i=0;i<63;i++) q63[i*i%63]=1; for(int i=0;i<65;i++) q65[i*i%65]=1; for(int i=0;i<11;i++) q11[i*i%11]=1; }
static inline int issq64(u64 t){ if(!(q64[t&63]&&q63[t%63]&&q65[t%65]&&q11[t%11])) return 0; u64 b=isqrt64(t); return b*b==t; }
/* 128-bit restklassen via 2^64 = 16 (mod 63), 16 (mod 65), 5 (mod 11) */
static inline unsigned m63(u128 t){ return (unsigned)(((u64)(t>>64)%63*16 + (u64)t%63)%63); }
static inline unsigned m65(u128 t){ return (unsigned)(((u64)(t>>64)%65*16 + (u64)t%65)%65); }
static inline unsigned m11(u128 t){ return (unsigned)(((u64)(t>>64)%11*5 + (u64)t%11)%11); }
static inline int issq128(u128 t){ if(!(q64[(u64)t&63]&&q63[m63(t)]&&q65[m65(t)]&&q11[m11(t)])) return 0; u64 b=isqrt128(t); return (u128)b*b==t; }
/* hyperbool 64-bit: stappen = aantal f; -1 bij cap */
static long long hyp64(u64 m, long long cap, u64 *pf){ u64 s=isqrt64(m); u64 f=(s*s==m)?s:s+1; long long st=0;
  for(;;){ st++; u64 t=f*f-m; if(issq64(t)){ *pf=f; return st; } if(st>=cap) return -1; f++; } }
static long long hyp128(u128 m, long long cap, u64 *pf){ u64 s=isqrt128(m); u64 f=((u128)s*s==m)?s:s+1; long long st=0;
  for(;;){ st++; u128 t=(u128)f*f-m; if(issq128(t)){ *pf=f; return st; } if(st>=cap) return -1; f++; } }
/* ---- 64-bit Montgomery (ronde 22.5) ---- */
static u64 N, Ninv, R1;
static inline u64 mmul(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*Ninv; u128 mN=(u128)m*N; u64 lo=(u64)t; u64 c=(lo+(u64)mN)<lo; u64 r=(u64)(t>>64)+(u64)(mN>>64)+c; return r>=N? r-N : r; }
static inline u64 madd(u64 a,u64 b){ u64 s=a+b; if(s>=N||s<a) s-=N; return s; }
static inline u64 msub(u64 a,u64 b){ return a>=b? a-b : a+(N-b); }
static u64 to_mont(u64 x){ return (u64)((((u128)(x%N))<<64)%N); }
static u64 from_mont(u64 x){ return mmul(x,1); }
static void mont_init(u64 n){ N=n; u64 inv=1; for(int i=0;i<7;i++) inv*=2-N*inv; Ninv=(u64)0-inv; R1=((u128)1<<64)%N; }
static unsigned char *sv; static void zeefk(int n){ sv=calloc(n+1,1); for(int i=2;i<=n;i++) sv[i]=1; for(int i=2;(long)i*i<=n;i++) if(sv[i]) for(int j=i*i;j<=n;j+=i) sv[j]=0; }
static long rho64(u64 n, u64 c, long cap, int m, u64 *fac){
  mont_init(n); u64 cm=to_mont(c); u64 y=to_mont(2), x=y, ys=y, q=R1, g=1; long r=1, it=0;
  do{ x=y; for(long i=0;i<r;i++) y=madd(mmul(y,y),cm); long k=0;
    do{ ys=y; long lim=(m<r-k)?m:(r-k); for(long i=0;i<lim;i++){ y=madd(mmul(y,y),cm); q=mmul(q, x>y?x-y:y-x); } it+=lim; g=gcd(from_mont(q),n); k+=m; } while(k<r && g==1);
    r*=2; if(it>cap) return -1; } while(g==1);
  if(g==n){ do{ ys=madd(mmul(ys,ys),cm); g=gcd(from_mont(x>ys?x-ys:ys-x),n); it++; } while(g==1); }
  if(g==n||g==1) return -1; *fac=g; return it; }
static long rho2(u64 n, long cap, u64 *fac){
  mont_init(n); u64 c1=to_mont(1), c2=to_mont(3); const int m=128;
  u64 y1=to_mont(2), y2=to_mont(5), x1=y1, x2=y2, q1=R1, q2=R1, ys1=y1, ys2=y2; long r=1, it=0;
  for(;;){ x1=y1; x2=y2; for(long i=0;i<r;i++){ y1=madd(mmul(y1,y1),c1); y2=madd(mmul(y2,y2),c2); } long k=0;
    while(k<r){ ys1=y1; ys2=y2; long lim=(m<r-k)?m:(r-k);
      for(long i=0;i<lim;i++){ y1=madd(mmul(y1,y1),c1); y2=madd(mmul(y2,y2),c2); q1=mmul(q1, x1>y1?x1-y1:y1-x1); q2=mmul(q2, x2>y2?x2-y2:y2-x2); }
      it+=lim; k+=m; u64 g1=gcd(from_mont(q1),n), g2=gcd(from_mont(q2),n);
      if(g1>1&&g1<n){ *fac=g1; return it; } if(g2>1&&g2<n){ *fac=g2; return it; }
      if(g1==n){ u64 g=1; do{ ys1=madd(mmul(ys1,ys1),c1); g=gcd(from_mont(x1>ys1?x1-ys1:ys1-x1),n); it++; } while(g==1); if(g<n){ *fac=g; return it; } q1=R1; }
      if(g2==n){ u64 g=1; do{ ys2=madd(mmul(ys2,ys2),c2); g=gcd(from_mont(x2>ys2?x2-ys2:ys2-x2),n); it++; } while(g==1); if(g<n){ *fac=g; return it; } q2=R1; } }
    r*=2; if(it>cap) return -1; } }
static long pm1(u64 n, u64 B1, u64 *fac){ mont_init(n); u64 a=to_mont(3); long muls=0;
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; u64 r=R1, base=a, e=pe; while(e){ if(e&1) r=mmul(r,base); base=mmul(base,base); e>>=1; muls+=2; } a=r; }
  u64 g=gcd(from_mont(msub(a,R1)),n); *fac=(g>1&&g<n)? g:0; return muls; }
/* beste rho 64-bit: p-1 (700) dan twee ketens; geeft tijd (s) */
static double best_rho64(u64 n, u64 *fac){ double t0=now(); long mm=pm1(n,700,fac); (void)mm; if(!*fac){ long it=rho2(n,4000000000L,fac); if(it<0){ rho64(n,1,4000000000L,64,fac); } } return now()-t0; }
static double plain_rho64(u64 n, u64 *fac){ double t0=now(); long it=rho64(n,1,4000000000L,64,fac); if(it<0) rho64(n,3,4000000000L,64,fac); return now()-t0; }
/* ---- 128-bit Montgomery (ronde 20.4 / 22.6) ---- */
static u128 N2, Ninv2, R12, R22;
static void mul_full(u128 a, u128 b, u128 *hi, u128 *lo){ u64 a0=(u64)a, a1=(u64)(a>>64), b0=(u64)b, b1=(u64)(b>>64);
  u128 p00=(u128)a0*b0, p01=(u128)a0*b1, p10=(u128)a1*b0, p11=(u128)a1*b1; u128 mid=(p00>>64)+(u64)p01+(u64)p10;
  *lo=(mid<<64)|(u64)p00; *hi=p11+(p01>>64)+(p10>>64)+(mid>>64); }
static inline u128 mmul2(u128 a, u128 b){ u128 hi,lo; mul_full(a,b,&hi,&lo); u128 m=lo*Ninv2; u128 mh,ml; mul_full(m,N2,&mh,&ml); u128 s=lo+ml; u128 c=(s<lo); u128 t=hi+mh+c; if(t>=N2) t-=N2; return t; }
static inline u128 madd2(u128 a, u128 b){ u128 s=a+b; if(s>=N2||s<a) s-=N2; return s; }
static u128 to_mont2(u128 x){ x%=N2; return mmul2(x,R22); }
static void mont_init2(u128 n){ N2=n; u128 inv=1; for(int i=0;i<8;i++) inv*=2-N2*inv; Ninv2=(u128)0-inv; R12=((u128)0-N2)%N2; R22=R12; for(int i=0;i<128;i++) R22=madd2(R22,R22); }
static u128 gcd128(u128 a, u128 b){ while(b){ u128 t=a%b; a=b; b=t; } return a; }
static long long rho128(u128 n, u128 c, long long cap, u128 *fac){
  mont_init2(n); u128 cm=to_mont2(c); u128 y=to_mont2(2), x=y, ys=y, q=R12; u128 g=1; long long r=1, it=0; const int m=128;
  do{ x=y; for(long long i=0;i<r;i++){ y=madd2(mmul2(y,y),cm); } long long k=0;
    do{ ys=y; long long lim=(m<r-k)?m:(r-k); for(long long i=0;i<lim;i++){ y=madd2(mmul2(y,y),cm); q=mmul2(q, x>y?x-y:y-x); } it+=lim; g=gcd128(mmul2(q,1),n); k+=m; } while(k<r && g==1);
    r*=2; if(it>cap) return -1; } while(g==1);
  if(g==n){ do{ ys=madd2(mmul2(ys,ys),cm); g=gcd128(mmul2(x>ys?x-ys:ys-x,1),n); it++; } while(g==1); }
  if(g==n||g==1) return -1; *fac=g; return it; }
static double best_rho128(u128 n, u128 *fac){ double t0=now(); long long it=rho128(n,1,400000000LL,fac); if(it<0) rho128(n,3,400000000LL,fac); return now()-t0; }
static u64 rng_s=0x9E3779B97F4A7C15ULL; static u64 rnd(){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }
static void p128(u128 x, char *buf){ char t[64]; int i=0; if(!x){ strcpy(buf,"0"); return; } while(x){ t[i++]='0'+(int)(x%10); x/=10; } int j=0; while(i) buf[j++]=t[--i]; buf[j]=0; }
int main(){
  init_qr(); zeefk(200000); double T0=now();
  printf("# Ronde 23 idee 6: de haarlijn van de hyperbool. Per m: t_stap (hyperbool met QR-zeef), t_rho (beste rho uit 22.5: p-1 B1=700 + twee ketens; 128-bit: Brent batch 128),\n");
  printf("# d* = t_rho/t_stap, a* = ceil(sqrt m) + d*, r* = exp(2 acosh(a*/sqrt m)); controle: semipriem met r ~ r* echt gemeten. 20 getallen per m (128-bit: 10, 10^30: 3), rho-tijd = gemiddelde van de methode over de getallen (per getal beste van 3 herhalingen). 1 kern naast de nice-10 RSA-100-run.\n\n");
  int ks[]={12,14,16,18,20,30}; double lm[6], lr[6], Kd[6]; int nk=0;
  printf("%-5s %-6s | %-10s %-10s %-10s | %-10s %-11s %-9s %-9s %-10s | controle r~r*: t_hyp / t_rho(gem.)\n","k","bits","t_stap ns","t_rho us","rho plain","d*","d*/m^1/4","r*-1","theta*","14 m^-1/8");
  for(int ik=0;ik<6;ik++){ int k=ks[ik]; int wide = k>18; int K = (k==30)?3:(wide?10:20);
    double tstep_sum=0, trho_sum=0, trho_plain_sum=0; int cnt=0;
    long double m_ld = powl(10.0L,k);
    for(int i=0;i<K;i++){
      /* gebalanceerd getal met d ~ 2e5..1e6 stappen voor de stapkost: r - 1 = sqrt(8 d / sqrt m) */
      long double sm = sqrtl(m_ld); double dtarget = 300000; long double r = 1 + sqrtl(8*dtarget/sm);
      u64 p = nextprime((u64)(sm/sqrtl(r)*(1+0.02*(rnd()%100)/100.0))); u64 q = nextprime((u64)((long double)p*r));
      double tstep; u64 f;
      if(!wide){ u64 mm=p*q; double t0=now(); long long st=hyp64(mm,50000000LL,&f); tstep=(now()-t0)/st; if(f!=(p+q)/2) printf("fout hyp64\n"); }
      else { u128 mm=(u128)p*q; double t0=now(); long long st=hyp128(mm,50000000LL,&f); tstep=(now()-t0)/st; if(f!=(p+q)/2) printf("fout hyp128\n"); }
      /* rho op een gebalanceerd getal (p ~ sqrt m): 3 herhalingen, beste */
      u64 p2 = nextprime((u64)(sm*(1-0.05*(rnd()%100)/100.0))); u64 q2 = nextprime((u64)(sm*(1+0.05+0.05*(rnd()%100)/100.0)));
      double trho=1e9, trp=1e9;
      if(!wide){ u64 mm=p2*q2; u64 fac; for(int rep=0;rep<3;rep++){ double t=best_rho64(mm,&fac); if(fac!=p2&&fac!=q2) printf("fout rho64\n"); if(t<trho) trho=t; t=plain_rho64(mm,&fac); if(t<trp) trp=t; } }
      else { u128 mm=(u128)p2*q2; u128 fac; int reps=(k==30)?1:3; for(int rep=0;rep<reps;rep++){ double t=best_rho128(mm,&fac); if(fac!=p2&&fac!=q2) printf("fout rho128\n"); if(t<trho) trho=t; } trp=trho; }
      tstep_sum+=tstep; trho_sum+=trho; trho_plain_sum+=trp; cnt++; }
    double tstep=tstep_sum/cnt, trho=trho_sum/cnt, trp=trho_plain_sum/cnt; double dstar=trho/tstep; long double sm=sqrtl(m_ld);
    double astar=(double)(sm)+dstar; double th=acosh(astar/(double)sm); double rstar=exp(2*th);
    /* controle: semipriem met r ~ r* */
    long double rr=rstar; u64 pc=nextprime((u64)(sm/sqrtl(rr))); u64 qc=nextprime((u64)((long double)pc*rr)); double thyp, trc; u64 f;
    if(!wide){ u64 mm=pc*qc; double t0=now(); long long st=hyp64(mm,4000000000LL,&f); thyp=now()-t0; u64 fac; trc=best_rho64(mm,&fac); (void)st; }
    else { u128 mm=(u128)pc*qc; double t0=now(); long long st=hyp128(mm,4000000000LL,&f); thyp=now()-t0; u128 fac; trc=best_rho128(mm,&fac); (void)st; }
    printf("%-5d %-6s | %-10.3f %-10.2f %-10.2f | %-10.3g %-11.2f %-9.4f %-9.4f %-10.4f | %.2f us / %.2f us gem. (verh. %.2f; rho op dit getal %.2f us, r = %.4f)\n", k, wide?"128":"64", 1e9*tstep, 1e6*trho, 1e6*trp, dstar, dstar/pow(10.0,k/4.0), rstar-1, th, 14*pow(10.0,-k/8.0), 1e6*thyp, 1e6*trho, thyp/trho, 1e6*trc, (double)qc/pc);
    lm[nk]=k*log(10.0); lr[nk]=log(rstar-1); Kd[nk]=dstar/pow(10.0,k/4.0); nk++; }
  /* fit */
  double sx=0,sy=0,sxx=0,sxy=0; for(int i=0;i<4;i++){ sx+=lm[i]; sy+=lr[i]; sxx+=lm[i]*lm[i]; sxy+=lm[i]*lr[i]; }
  double s64=(4*sxy-sx*sy)/(4*sxx-sx*sx), a64=(sy-s64*sx)/4;
  sx=sy=sxx=sxy=0; for(int i=0;i<nk;i++){ sx+=lm[i]; sy+=lr[i]; sxx+=lm[i]*lm[i]; sxy+=lm[i]*lr[i]; }
  double sall=(nk*sxy-sx*sy)/(nk*sxx-sx*sx), aall=(sy-sall*sx)/nk;
  printf("\nfit r*-1 = C m^(-g): 64-bit (10^12..10^18): g = %.4f, C = %.2f; alle zes: g = %.4f, C = %.2f; theorie g = 1/8 (d* ~ m^1/4, r-1 ~ sqrt(8 d*/sqrt m)); ronde 16.6: 13,3 m^-0,1226\n", -s64, exp(a64), -sall, exp(aall));
  printf("128-bit springt omhoog: rho kost daar 4-5x meer per iteratie (u128 Montgomery) terwijl de hyperboolstap maar ~1,5x duurder wordt; r* hangt dus van de implementatiebreedte af, niet alleen van m.\n");
  double Kmean=0; for(int i=0;i<4;i++) Kmean+=Kd[i]; Kmean/=4;
  /* telling haarlijn: d <= K m^(1/4), exact voor X = 1e6 .. 1e9 met HL-som */
  printf("\n# Haarlijn-telling: N_h(X) = #{m = pq <= X, 3 <= p < q priem, d = f - ceil(sqrt m) <= K m^(1/4)} met K = %.2f (64-bit gemiddelde); HL-som 4 C2 w(b)/(ln p ln q) over dezelfde (f, b).\n", Kmean);
  u64 fmax=(u64)ceil(sqrt(1e9))+2; u64 Lz=fmax+(u64)(sqrt(2*Kmean)*pow((double)fmax,0.75))+10;
  unsigned char *comp=calloc(Lz+1,1); comp[0]=comp[1]=1; for(u64 i=2;i*i<=Lz;i++) if(!comp[i]) for(u64 j=i*i;j<=Lz;j+=i) comp[j]=1;
  u64 bmax=(u64)(sqrt(2*Kmean)*pow((double)fmax,0.75))+2; double *w=malloc((bmax+1)*sizeof(double));
  for(u64 b=1;b<=bmax;b++){ double ww=1; u64 x=b; while(!(x&1)) x>>=1; for(u64 l=3;l*l<=x;l+=2) if(x%l==0){ ww*=(l-1.0)/(l-2.0); while(x%l==0) x/=l; } if(x>1) ww*=(x-1.0)/(x-2.0); w[b]=ww; }
  const double C2=0.6601618158468696; double XS[4]={1e6,1e7,1e8,1e9}; u64 Nh[4]={0}; double HL[4]={0}; u64 N0[4]={0};
  for(u64 f=4; f<=fmax; f++){
    /* d* hangt van m af; gebruik m ~ f^2 (b << f): dstar = K sqrt f; bmax: b^2 < (d*+1)(2f-d*-1) */
    double ds=Kmean*sqrt((double)f); double bm=sqrt((ds+1)*(2*f-ds-1)); u64 B=(u64)bm+1;
    for(u64 b=1;b<=B;b++){ u64 p=f-b, q=f+b; if(p<3) break; if(((f+b)&1)==0) continue; u64 m=p*q;
      /* exacte d: ceil(sqrt m) */ u64 s=isqrt64(m); u64 cs=(s*s==m)?s:s+1; double d=(double)(f-cs); double dst=Kmean*pow((double)m,0.25); if(d>dst) continue;
      double hl=4*C2*w[b]/(log((double)p)*log((double)q));
      for(int k=0;k<4;k++) if((double)m<=XS[k]){ HL[k]+=hl; if(!comp[p]&&!comp[q]){ Nh[k]++; if(d==0) N0[k]++; } } } }
  double semi[4]={0}; /* exacte semipriemtelling pq<=X, 3<=p<q */
  { u64 LL=(u64)(1e9/3)+1; unsigned char *c=calloc(LL/16+2,1); /* oneven bitzeef */ 
    for(u64 i=3;i*i<=LL;i+=2){ u64 kk=(i-1)/2; if(c[kk>>3]&(1<<(kk&7))) continue; for(u64 j=i*i;j<=LL;j+=2*i){ u64 k2=(j-1)/2; c[k2>>3]|=(1<<(k2&7)); } }
    /* pi tabel per prefix via cumulatief: tel voor elke X: sum_p (pi(X/p) - pi(p)) */
    u64 npr=0; u64 *pl=malloc(sizeof(u64)*(LL/8+10)); for(u64 i=3;i<=LL;i+=2){ u64 kk=(i-1)/2; if(!(c[kk>>3]&(1<<(kk&7)))) pl[npr++]=i; }
    for(int k=0;k<4;k++){ double X=XS[k]; u64 cnt=0; for(u64 i=0;i<npr;i++){ u64 p=pl[i]; if((double)p*p>X) break; u64 lim=(u64)(X/p); /* aantal priemen in (p, lim] via binaire zoek */ u64 lo=i+1, hi=npr; while(lo<hi){ u64 mid=(lo+hi)/2; if(pl[mid]<=lim) lo=mid+1; else hi=mid; } cnt+=lo-(i+1); } semi[k]=(double)cnt; }
    free(c); free(pl); }
  printf("%-8s %-10s %-12s %-10s %-12s %-10s %-10s\n","X","N_h exact","HL-som","verh.","#semipriem","aandeel","N0 (d=0)");
  double lx[4], ly[4];
  for(int k=0;k<4;k++){ printf("%-8.0e %-10llu %-12.0f %-10.4f %-12.0f %-10.2e %-10llu\n", XS[k], (unsigned long long)Nh[k], HL[k], Nh[k]/HL[k], semi[k], Nh[k]/semi[k], (unsigned long long)N0[k]); lx[k]=log(XS[k]); ly[k]=log(Nh[k]*log(XS[k])*log(XS[k])); }
  sx=sy=sxx=sxy=0; for(int k=0;k<4;k++){ sx+=lx[k]; sy+=ly[k]; sxx+=lx[k]*lx[k]; sxy+=lx[k]*ly[k]; } double e=(4*sxy-sx*sy)/(4*sxx-sx*sx);
  printf("fit N_h(X) ~ X^e / ln^2 X: e = %.4f (heuristiek 7/8 = 0,875: b_max ~ f^(3/4)); aandeel van alle semipriemen daalt als X^(-1/8) ln X/ln ln X: bij X = 10^30 (RSA-formaat 15+15 cijfers) ~ %.1e\n", e, (Nh[3]/semi[3])*pow(1e21, -1.0/8)*(log(1e30)/log(1e9))*(log(log(1e9))/log(log(1e30))));
  printf("\ntijd %.1f s\n", now()-T0);
  return 0; }

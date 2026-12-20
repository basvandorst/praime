/* Ronde 20, idee 4: ECM-licht (Montgomery-krommen, Suyama-parametrisatie, stage 1 ladder + standaard stage 2) tegen Pollard-Brent-rho,
   beide in dezelfde 128-bit Montgomery-rekenkunde (N < 2^126), zodat de seconden eerlijk vergelijkbaar zijn.
   Testgetallen: p ~ 1e7 .. 1e15 (nextprime), q = nextprime(10 p (1+jitter)); 3 getallen per grootte.
   gcc -O2 -o code/r20_04_ecm code/r20_04_ecm.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
/* ---- 128-bit Montgomery ---- */
static u128 N, Ninv, R1, R2;   /* R = 2^128; Ninv = -N^{-1} mod 2^128; R1 = R mod N; R2 = R^2 mod N */
static void mul_full(u128 a, u128 b, u128 *hi, u128 *lo){
  u64 a0=(u64)a, a1=(u64)(a>>64), b0=(u64)b, b1=(u64)(b>>64);
  u128 p00=(u128)a0*b0, p01=(u128)a0*b1, p10=(u128)a1*b0, p11=(u128)a1*b1;
  u128 mid=(p00>>64)+(u64)p01+(u64)p10;
  *lo=(mid<<64)|(u64)p00; *hi=p11+(p01>>64)+(p10>>64)+(mid>>64);
}
static inline u128 mmul(u128 a, u128 b){
  u128 hi,lo; mul_full(a,b,&hi,&lo); u128 m=lo*Ninv; u128 mh,ml; mul_full(m,N,&mh,&ml);
  u128 s=lo+ml; u128 c=(s<lo); u128 t=hi+mh+c; if(t>=N) t-=N; return t;
}
static inline u128 madd(u128 a, u128 b){ u128 s=a+b; if(s>=N||s<a) s-=N; return s; }
static inline u128 msub(u128 a, u128 b){ return a>=b? a-b : a+(N-b); }
static u128 to_mont(u128 x){ x%=N; return mmul(x,R2); }
static void mont_init(u128 n){
  N=n; u128 inv=1; for(int i=0;i<8;i++) inv*=2-N*inv; Ninv=(u128)0-inv;   /* inv = N^{-1} mod 2^128 */
  R1=((u128)0-N)%N; R2=R1; for(int i=0;i<128;i++) R2=madd(R2,R2);        /* R^2 = R * 2^128 */
}
static u128 gcd128(u128 a, u128 b){ while(b){ u128 t=a%b; a=b; b=t; } return a; }
/* ---- priemen ---- */
static unsigned char *sv; static int svN;
static void zeef(int n){ svN=n; sv=calloc(n+1,1); for(int i=2;i<=n;i++) sv[i]=1; for(int i=2;(long)i*i<=n;i++) if(sv[i]) for(int j=i*i;j<=n;j+=i) sv[j]=0; }
static u64 mulmod64(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod64(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod64(r,a,m); a=mulmod64(a,a,m); e>>=1;} return r; }
static int isprime64(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; } u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod64(B[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod64(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 nextprime(u64 n){ n|=1; while(!isprime64(n)) n+=2; return n; }
/* ---- rho (Brent) in Montgomery-vorm ---- */
static long long rho(u128 n, u128 c, long long cap, u128 *fac){
  mont_init(n); u128 cm=to_mont(c); u128 y=to_mont(2), x=y, ys=y, q=R1; u128 g=1; long long r=1, it=0; const int m=128;
  do{ x=y; for(long long i=0;i<r;i++){ y=madd(mmul(y,y),cm); } long long k=0;
    do{ ys=y; long long lim=(m<r-k)?m:(r-k); for(long long i=0;i<lim;i++){ y=madd(mmul(y,y),cm); q=mmul(q,msub(x>y?x-y:y-x,0)); } it+=lim;
      g=gcd128(q,n); k+=m; } while(k<r && g==1); r*=2; if(it>cap) return -1; } while(g==1);
  if(g==n){ do{ ys=madd(mmul(ys,ys),cm); g=gcd128(msub(x>ys?x-ys:ys-x,0),n); it++; } while(g==1); }
  if(g==n||g==1) return -1; *fac=g; return it;
}
/* ---- Montgomery-kromme: a24 = num/den (projectief), punt (X:Z) ---- */
static u128 A24n, A24d;
static void xdbl(u128 x, u128 z, u128 *x2, u128 *z2){
  u128 s=madd(x,z), d=msub(x,z); u128 s2=mmul(s,s), d2=mmul(d,d); u128 t=msub(s2,d2); /* t = 4xz */
  *x2=mmul(mmul(A24d,s2),d2); *z2=mmul(t, madd(mmul(A24d,d2), mmul(A24n,t)));
}
static void xadd(u128 x1,u128 z1,u128 x2,u128 z2,u128 xd,u128 zd,u128 *x3,u128 *z3){
  u128 u=mmul(msub(x1,z1),madd(x2,z2)), v=mmul(madd(x1,z1),msub(x2,z2)); u128 s=madd(u,v), d=msub(u,v);
  *x3=mmul(zd,mmul(s,s)); *z3=mmul(xd,mmul(d,d));
}
static void ladder(u128 x,u128 z,u64 k,u128 *xo,u128 *zo){
  if(k==1){ *xo=x; *zo=z; return; }
  u128 x1=x,z1=z,x2,z2; xdbl(x,z,&x2,&z2); int top=63; while(!((k>>top)&1)) top--;
  for(int i=top-1;i>=0;i--){ if((k>>i)&1){ xadd(x1,z1,x2,z2,x,z,&x1,&z1); xdbl(x2,z2,&x2,&z2); } else { xadd(x1,z1,x2,z2,x,z,&x2,&z2); xdbl(x1,z1,&x1,&z1); } }
  *xo=x1; *zo=z1;
}
static u64 rng_s=88172645463325252ULL; static u64 rnd(){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }
/* één kromme: 1 = factor gevonden; -1 = N zelf (mislukt); 0 niets */
static int ecm_curve(u128 n, u64 B1, u64 B2, u128 *fac, int D, long long *mults){
  u64 sigma=6+rnd()%4000000000ULL; u128 s=to_mont(sigma);
  u128 u=msub(mmul(s,s),to_mont(5)), v=mmul(to_mont(4),s);
  u128 x=mmul(mmul(u,u),u), z=mmul(mmul(v,v),v);
  u128 vmu=msub(v,u), t=mmul(mmul(vmu,vmu),vmu); A24n=mmul(t, madd(mmul(to_mont(3),u),v)); A24d=mmul(to_mont(16), mmul(mmul(mmul(u,u),u),v));
  /* stage 1 */
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; ladder(x,z,pe,&x,&z); }
  u128 g=gcd128(z,n); if(g==n) return -1; if(g>1){ *fac=g; return 1; }
  /* stage 2: baby j (oneven, ggd(j,D)=1, j<D), giant kD */
  static u128 bx[2048], bz[2048]; static int bj[2048]; int nb=0;
  for(int j=1;j<D;j+=2){ int ok=1; for(int l=3;l*l<=j;l+=2) ; /* ggd(j,D) */ { int jj=j, dd=D; while(dd){ int tt=jj%dd; jj=dd; dd=tt; } ok=(jj==1); } if(ok){ ladder(x,z,j,&bx[nb],&bz[nb]); bj[nb]=j; nb++; } }
  u128 xD,zD; ladder(x,z,D,&xD,&zD);
  u64 k0=B1/D; if(k0<2) k0=2;
  u128 xk,zk,xkm,zkm; ladder(x,z,(u64)(k0-1)*D,&xkm,&zkm); ladder(x,z,(u64)k0*D,&xk,&zk);
  u128 acc=R1; long long cnt=0;
  for(u64 k=k0; k*D<=B2+D; k++){
    for(int i=0;i<nb;i++){ u64 a=k*D+bj[i], b=k*D-bj[i]; if((a<=B2 && a>B1 && sv[a]) || (b<=B2 && b>B1 && sv[b])){ acc=mmul(acc, msub(mmul(xk,bz[i]), mmul(bx[i],zk))); cnt++; } }
    u128 xn,zn; xadd(xk,zk,xD,zD,xkm,zkm,&xn,&zn); xkm=xk; zkm=zk; xk=xn; zk=zn;
  }
  *mults+=cnt; g=gcd128(acc,n); if(g==n) return -1; if(g>1){ *fac=g; return 1; } return 0;
}
static double ecm(u128 n, u64 B1, u64 B2, int maxc, u128 *fac, int *curves){
  mont_init(n); int D = B2>200000? 2310 : 210; long long mu=0; double t0=now();
  for(int c=1;c<=maxc;c++){ int r=ecm_curve(n,B1,B2,fac,D,&mu); if(r==1){ *curves=c; return now()-t0; } }
  *curves=-1; return now()-t0;
}
static void p128(u128 v, char *buf){ char tmp[64]; int i=0; if(!v){ strcpy(buf,"0"); return; } while(v){ tmp[i++]='0'+(int)(v%10); v/=10; } for(int j=0;j<i;j++) buf[j]=tmp[i-1-j]; buf[i]=0; }

/* ---- 128-bit Miller–Rabin met Montgomery (n < 2^126), voor q tot 10^30 ---- */
static int isprime128(u128 n){
  if(n < 2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53};
  for(int i=0;i<16;i++){ if(n%B[i]==0) return n==B[i]; }
  if(n < ((u128)1<<63)) return isprime64((u64)n);
  mont_init(n); u128 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  u128 m1 = N - R1;  /* -1 in Montgomery-vorm */
  for(int i=0;i<16;i++){
    u128 a=to_mont(B[i]), x=R1; u128 e=d; u128 base=a;
    while(e){ if(e&1) x=mmul(x,base); base=mmul(base,base); e>>=1; }
    if(x==R1||x==m1) continue; int ok=0;
    for(int r=1;r<s;r++){ x=mmul(x,x); if(x==m1){ok=1;break;} }
    if(!ok) return 0; }
  return 1;
}
static u128 nextprime128(u128 n){ n|=1; while(!isprime128(n)) n+=2; return n; }
static u128 pow10_128(int d){ u128 r=1; for(int i=0;i<d;i++) r*=10; return r; }
static int ndig(u128 v){ char b[64]; p128(v,b); return strlen(b); }
/* Ronde 22 idee 6: gemeten rho en ECM voor N van 30/34/38 cijfers, p van 1e8 tot gebalanceerd.
   gcc -O2 -o code/r22_06_kaart3038 code/r22_06_kaart3038.c -lm */
int main(int argc, char **argv){
  zeef(6000000);
  long long RHOCAP = 10000000LL;  /* ~0,15 s */
  int digs[]={30,34,38}; int nd=3;
  double pexps[]={8,10,12,14,15,16,17,18,19}; int npe=9;
  printf("# Ronde 22 idee 6: gemeten tijden rho (Brent, Montgomery 128 bit) en ECM (Montgomery/Suyama, stage 1+2) voor N = p·q van 30, 34, 38 cijfers\n");
  printf("# 2 getallen per cel (jitter op p), q = nextprime128(10^d / p); rho-cap %lld iteraties (dan geëxtrapoleerd met 1,14·sqrt(p)·ns/it); ECM: B1 uit {300,1000,3000,10000,30000,100000}, max 400 krommen, B2 = 50·B1\n", RHOCAP);
  printf("digits log10p theta  | rho_it(gem)  rho_s(gem)  rho_ok  rho_ns_per_it | ECM_B1 krommen(gem) ECM_s(gem) ECM_ok | ECM/rho\n");
  u64 B1s[]={300,1000,3000,10000,30000,100000}; int nB=6;
  for(int di=0;di<nd;di++){ int d=digs[di]; u128 T=pow10_128(d);
    for(int pi=0;pi<npe;pi++){ double pe=pexps[pi]; if(pe > d/2.0) break;
      int nnum=2; u128 Ns[2]; u128 Ps[2], Qs[2];
      for(int j=0;j<nnum;j++){ double pv=pow(10.0,pe)*(1+0.0137*(j+1)); u128 P=nextprime128((u128)pv); u128 Q=nextprime128(T/P); if(Q<=P){ u128 t=P; P=Q; Q=t; } Ps[j]=P; Qs[j]=Q; Ns[j]=P*Q; }
      double th = 0.5*log((double)Qs[0]/(double)Ps[0]);
      /* rho */
      double tr=0; double itr=0; int okr=0; int capped=0; double nsit=0;
      for(int j=0;j<nnum;j++){ u128 fac; double t0=now(); long long it=rho(Ns[j],1,RHOCAP,&fac); double t=now()-t0;
        if(it>0 && (fac==Ps[j]||fac==Qs[j])){ okr++; tr+=t; itr+=it; nsit+=1e9*t/it; }
        else { capped++; nsit+=1e9*t/RHOCAP; tr+=t; } }
      double rho_s = okr? tr/okr : -1; double rho_it = okr? itr/okr : -1; double ns = nsit/nnum;
      if(okr<nnum){ /* extrapoleer: 1,14 sqrt(p) iteraties (ronde 21.3) */ double sp = sqrt((double)Ps[0]); rho_it = 1.14*sp; rho_s = rho_it*ns*1e-9; }
      /* ECM: kies B1 met laagste totale tijd, maar stop raster als tijd oploopt */
      double bestT=1e30; u64 bestB=0; double bestC=0; int bestOK=0;
      for(int k=0;k<nB;k++){ u64 B1=B1s[k]; if(pe<=10 && B1>3000) break; if(pe<=14 && B1>30000) break; if(pe>=16 && B1<3000) continue;
        double tt=0; int cc=0; int ok=0;
        for(int j=0;j<nnum;j++){ rng_s=88172645463325252ULL+7*j+13*k+d; int curves; u128 f; double te=ecm(Ns[j],B1,50*B1,400,&f,&curves);
          tt+=te; if(curves>0 && (f==Ps[j]||f==Qs[j])){ ok++; cc+=curves; } }
        if(ok==nnum && tt<bestT){ bestT=tt; bestB=B1; bestC=(double)cc/nnum; bestOK=ok; }
        if(ok==nnum && bestT<tt*0.5 && B1>bestB) break; }
      printf("%2d  %5.1f  %6.3f  | %11.3g  %10.3e  %d/%d%s  %6.1f | %6llu  %8.1f  %10.3e  %d/%d | %8.3f\n", d, pe, th, rho_it, rho_s, okr, nnum, capped? "(ext)":"     ", ns, (unsigned long long)bestB, bestC, bestB? bestT/nnum:-1.0, bestOK, nnum, bestB&&rho_s>0? (bestT/nnum)/rho_s : -1.0);
      fflush(stdout);
    }
  }
  return 0;
}

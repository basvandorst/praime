/* Ronde 28, idee 5: hyperbool bit-parallel. Voor vaste m is per modulus l de verzameling toegestane f mod l (f^2 - m kwadraatrest mod l) vast;
   per 64 opeenvolgende f-waarden geeft een AND van vooraf berekende 64-bit vensters (een per modulus, verschoven met f mod l) de kandidaten die
   nog een isqrt-toets nodig hebben. Vergeleken met de stap-voor-stap QR-toets van ronde 15.6/23.6 (q64, q63, q65, q11 per f).
   Bekend principe (Fermat-zeef / wiel, ronde 18.8); nieuw is de meting van de stapkost en de verschuiving van de haarlijn r*.
   gcc -O2 -o code/r28_05_hyperbool_bits code/r28_05_hyperbool_bits.c -lm */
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
static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
static u64 isqrt128(u128 n){ u64 r=(u64)sqrtl((long double)n); while((u128)r*r>n) r--; while((u128)(r+1)*(r+1)<=n) r++; return r; }
/* ---- oude methode (23.6) ---- */
static unsigned char q64[64],q63[63],q65[65],q11[11];
static void init_qr(){ for(int i=0;i<64;i++) q64[i*i%64]=1; for(int i=0;i<63;i++) q63[i*i%63]=1; for(int i=0;i<65;i++) q65[i*i%65]=1; for(int i=0;i<11;i++) q11[i*i%11]=1; }
static inline int issq64(u64 t){ if(!(q64[t&63]&&q63[t%63]&&q65[t%65]&&q11[t%11])) return 0; u64 b=isqrt64(t); return b*b==t; }
static inline unsigned m63(u128 t){ return (unsigned)(((u64)(t>>64)%63*16 + (u64)t%63)%63); }
static inline unsigned m65(u128 t){ return (unsigned)(((u64)(t>>64)%65*16 + (u64)t%65)%65); }
static inline unsigned m11(u128 t){ return (unsigned)(((u64)(t>>64)%11*5 + (u64)t%11)%11); }
static inline int issq128(u128 t){ if(!(q64[(u64)t&63]&&q63[m63(t)]&&q65[m65(t)]&&q11[m11(t)])) return 0; u64 b=isqrt128(t); return (u128)b*b==t; }
static long long hyp64_old(u64 m, long long cap, u64 *pf){ u64 s=isqrt64(m); u64 f=(s*s==m)?s:s+1; long long st=0;
  for(;;){ st++; u64 t=f*f-m; if(issq64(t)){ *pf=f; return st; } if(st>=cap) return -1; f++; } }
static long long hyp128_old(u128 m, long long cap, u64 *pf){ u64 s=isqrt128(m); u64 f=((u128)s*s==m)?s:s+1; long long st=0;
  for(;;){ st++; u128 t=(u128)f*f-m; if(issq128(t)){ *pf=f; return st; } if(st>=cap) return -1; f++; } }
/* ---- nieuwe methode: vensters ---- */
#define NMOD 10
static const int MODS[NMOD]={64,63,65,11,17,19,23,29,31,37};
static u64 *W[NMOD]; static int step64[NMOD];
static int sqmod(int r, int l){ for(int i=0;i<l;i++) if(i*i%l==r) return 1; return 0; }
static void build_windows(u128 m, int nmod){
  for(int k=0;k<nmod;k++){ int l=MODS[k]; unsigned mm=(unsigned)(m%l);
    unsigned char *ok=malloc(l); for(int r=0;r<l;r++){ int t=(int)(((long)r*r - (long)mm)%l); if(t<0) t+=l; ok[r]=sqmod(t,l); }
    W[k]=malloc(sizeof(u64)*l); for(int s=0;s<l;s++){ u64 w=0; for(int j=0;j<64;j++) if(ok[(s+j)%l]) w|=1ULL<<j; W[k][s]=w; }
    step64[k]=64%l; free(ok); }
}
static double survive(int nmod){ double f=1; for(int k=0;k<nmod;k++){ int l=MODS[k]; double c=0; for(int s=0;s<l;s++) c+=__builtin_popcountll(W[k][s]); f*=c/(64.0*l); } return f; }
static long long hyp64_new(u64 m, long long cap, u64 *pf, int nmod, long long *ntest){
  u64 s0=isqrt64(m); u64 f0=(s0*s0==m)?s0:s0+1; int sm[NMOD]; for(int k=0;k<nmod;k++) sm[k]=(int)(f0%MODS[k]);
  long long words=0; *ntest=0;
  for(;;){ u64 mask=~0ULL; for(int k=0;k<nmod;k++) mask&=W[k][sm[k]];
    while(mask){ int j=__builtin_ctzll(mask); mask&=mask-1; u64 f=f0+64*words+j; u64 t=f*f-m; (*ntest)++; u64 b=isqrt64(t); if(b*b==t){ *pf=f; return 64*words+j+1; } }
    words++; if(64*words>=cap) return -1;
    for(int k=0;k<nmod;k++){ int s=sm[k]+step64[k]; if(s>=MODS[k]) s-=MODS[k]; sm[k]=s; } }
}
static long long hyp128_new(u128 m, long long cap, u64 *pf, int nmod, long long *ntest){
  u64 s0=isqrt128(m); u64 f0=((u128)s0*s0==m)?s0:s0+1; int sm[NMOD]; for(int k=0;k<nmod;k++) sm[k]=(int)(f0%MODS[k]);
  long long words=0; *ntest=0;
  for(;;){ u64 mask=~0ULL; for(int k=0;k<nmod;k++) mask&=W[k][sm[k]];
    while(mask){ int j=__builtin_ctzll(mask); mask&=mask-1; u64 f=f0+64*words+j; u128 t=(u128)f*f-m; (*ntest)++; u64 b=isqrt128(t); if((u128)b*b==t){ *pf=f; return 64*words+j+1; } }
    words++; if(64*words>=cap) return -1;
    for(int k=0;k<nmod;k++){ int s=sm[k]+step64[k]; if(s>=MODS[k]) s-=MODS[k]; sm[k]=s; } }
}
static u64 rng_s=0x9E3779B97F4A7C15ULL; static u64 rnd(){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }
int main(){
  init_qr(); double T0=now();
  printf("# Ronde 28 idee 5: hyperbool bit-parallel (64 kandidaten per woord, AND van venstermaskers per modulus) tegen de QR-toets per stap (23.6).\n");
  printf("# Per m: 6 getallen met d ~ 0.8e7-2.4e7 stappen (q/p zo gekozen), alle uitkomsten gecontroleerd tegen (p+q)/2; 1 kern naast de nice-10 RSA-100-run.\n\n");
  int ks[]={12,14,16,18,20,30}; double trho[]={10.22,20.75,47.99,291.19,2600.84,626587.28}; /* us, uit results/r23_06.txt */
  double rold_[]={0.2405,0.1194,0.0726,0.0455,0.0369,0.0018};
  int nmods[]={4,7,10};
  printf("%-4s %-4s | %-10s | %-10s %-10s %-10s | %-9s %-9s %-9s | %-8s %-8s %-8s\n","k","bits","oud ns/st","4 mod","7 mod","10 mod","surv4","surv7","surv10","x4","x7","x10");
  double best_speed[6]; int best_n[6]; double nso_k[6], nsn_k[6];
  for(int ik=0;ik<6;ik++){ int k=ks[ik]; int wide=k>18; long double m_ld=powl(10.0L,k), sm=sqrtl(m_ld);
    double told=0, tnew[3]={0,0,0}, sv[3]={0,0,0}; long long stsum=0, tests[3]={0,0,0}; int cnt=0;
    for(int i=0;i<6;i++){
      double dtarget=8000000*(1+(rnd()%7)/3.0); long double r=1+sqrtl(8*dtarget/sm);
      u64 p=nextprime((u64)(sm/sqrtl(r)*(1+0.02*(rnd()%100)/100.0))); u64 q=nextprime((u64)((long double)p*r)); u64 fe=(p+q)/2;
      u128 mm=(u128)p*q; u64 f; long long st;
      double t0=now(); st = wide? hyp128_old(mm,100000000LL,&f) : hyp64_old((u64)mm,100000000LL,&f); told+=now()-t0; if(f!=fe) printf("FOUT oud\n"); stsum+=st;
      for(int v=0;v<3;v++){ build_windows(mm,nmods[v]); if(i==0) sv[v]=survive(nmods[v]); long long nt; t0=now();
        long long st2 = wide? hyp128_new(mm,100000000LL,&f,nmods[v],&nt) : hyp64_new((u64)mm,100000000LL,&f,nmods[v],&nt); tnew[v]+=now()-t0; tests[v]+=nt;
        if(f!=fe) printf("FOUT nieuw (%d mod)\n",nmods[v]); if(st2!=st) printf("stappen verschillen %lld %lld\n",st,st2);
        for(int kk=0;kk<nmods[v];kk++) free(W[kk]); }
      cnt++; }
    double nso=1e9*told/stsum; double nsn[3]; for(int v=0;v<3;v++) nsn[v]=1e9*tnew[v]/stsum;
    int bi=0; for(int v=1;v<3;v++) if(nsn[v]<nsn[bi]) bi=v; best_speed[ik]=nso/nsn[bi]; best_n[ik]=nmods[bi]; nso_k[ik]=nso; nsn_k[ik]=nsn[bi];
    printf("%-4d %-4s | %-10.3f | %-10.3f %-10.3f %-10.3f | %-9.2e %-9.2e %-9.2e | %-8.2f %-8.2f %-8.2f   (isqrt-toetsen per 64 f: %.2f / %.2f / %.2f)\n", k, wide?"128":"64", nso, nsn[0],nsn[1],nsn[2], sv[0],sv[1],sv[2], nso/nsn[0],nso/nsn[1],nso/nsn[2],
      64.0*tests[0]/stsum, 64.0*tests[1]/stsum, 64.0*tests[2]/stsum);
  }
  printf("\nOverleving per modulus (aandeel f waarvoor f^2 - m kwadraatrest is): theorie ~ (l+1)/(2l) voor priem l; 64: 12/64 ... product van 4 moduli ~ 1e-2, van 10 ~ 1e-4.\n");
  printf("\n# Haarlijn r* bij de nieuwe stapkost (t_rho uit 23.6 ongewijzigd): d*_nieuw = d*_oud x versnelling; r* - 1 = exp(2 acosh(1 + d*/sqrt m)) - 1 ~ sqrt(8 d*/sqrt m) (dus ~ sqrt(versnelling)).\n");
  printf("%-4s | %-10s %-10s | %-10s %-10s | %-12s %-12s\n","k","t_oud ns","t_nieuw ns","r*-1 oud","r*-1 nieuw","verh.","sqrt(versn.)");
  double lm[6], lr[6];
  for(int ik=0;ik<6;ik++){ int k=ks[ik]; long double sm=sqrtl(powl(10.0L,k)); double dold=trho[ik]*1e-6/ (1e-9* (ik<4? 1.2:1.56) ); (void)dold;
    /* oude r* uit 23.6 overnemen; nieuwe d* = d*_oud x versnelling: d*_oud = sqrt m ((sqrt r + 1/sqrt r)/2 - 1) */
    double rold=1+rold_[ik]; double dstar_old=(double)sm*((sqrt(rold)+1/sqrt(rold))/2-1); double dstar_new=dstar_old*best_speed[ik];
    double rnew=exp(2*acosh(1+dstar_new/(double)sm));
    printf("%-4d | %-10.3f %-10.3f | %-10.4f %-10.4f | %-12.3f %-12.3f   (%d moduli)\n", k, nso_k[ik], nsn_k[ik], rold-1, rnew-1, (rnew-1)/(rold-1), sqrt(best_speed[ik]), best_n[ik]);
    lm[ik]=k*log(10.0); lr[ik]=log(rnew-1); }
  double sx=0,sy=0,sxx=0,sxy=0; for(int i=0;i<4;i++){ sx+=lm[i]; sy+=lr[i]; sxx+=lm[i]*lm[i]; sxy+=lm[i]*lr[i]; } double g=-(4*sxy-sx*sy)/(4*sxx-sx*sx), C=exp((sy+g*sx)/4);
  printf("fit nieuw (64-bit, 10^12..10^18): r* - 1 = %.2f m^(-%.4f)  (23.6: 6,1 m^-0,119; theorie 1/8)\n", C, g);
  printf("Haarlijn-aandeel (23.6): N_h ~ sqrt(K): bij versnelling S groeit het aandeel semipriemen in de haarlijn met sqrt(S); bij X = 10^9 van 2,3 %% naar ~%.1f %%, bij 10^30 van 1,3e-4 naar ~%.1e.\n", 2.3*sqrt(best_speed[2]), 1.3e-4*sqrt(best_speed[4]));
  printf("Eerlijk: de rho-tijden zijn niet opnieuw gemeten (23.6-waarden); timing +-20 %% naast de nice-run; de versnelling is op dezelfde getallen met dezelfde d gemeten.\n");
  printf("\ntijd %.1f s\n", now()-T0);
  return 0; }

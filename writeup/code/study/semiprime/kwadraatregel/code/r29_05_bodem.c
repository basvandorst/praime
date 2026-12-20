/* Ronde 29, idee 5: bodem van de ladder. Alle f = (p+q)/2 voor (A) alle 13 861 veldstippen (p<q<1000) en (B) alle oneven semipriemen <= 3e5 (en 1e6):
   collectief: kleinste-priemfactor-zeef (16.2); individueel: bit-parallelle hyperbool (28.5, 4 moduli), QR-hyperbool per stap (23.6), proefdeling met wiel 2.3.5,
   Brent-rho met Montgomery (22.5). Alle methoden geven dezelfde checksum; de 7 puzzelrijen worden gecontroleerd.
   gcc -O2 -o code/r29_05_bodem code/r29_05_bodem.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static u64 isqrt64(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
static u64 gcd(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
/* ---- zeef ---- */
static uint32_t *spf;
static void spf_sieve(uint32_t N){ spf=calloc((size_t)N+1,4); for(uint32_t i=2;i<=N;i++) if(!spf[i]){ spf[i]=i; if((u64)i*i<=N) for(uint32_t j=i*i;j<=N;j+=i) if(!spf[j]) spf[j]=i; } }
/* ---- hyperbool per stap (QR-toets) ---- */
static unsigned char q64[64],q63[63],q65[65],q11[11];
static void init_qr(){ for(int i=0;i<64;i++) q64[i*i%64]=1; for(int i=0;i<63;i++) q63[i*i%63]=1; for(int i=0;i<65;i++) q65[i*i%65]=1; for(int i=0;i<11;i++) q11[i*i%11]=1; }
static u64 hyp_old(u64 m, long long *steps){ u64 s=isqrt64(m); u64 f=(s*s==m)?s:s+1; long long st=0;
  for(;;){ st++; u64 t=f*f-m; if(q64[t&63]&&q63[t%63]&&q65[t%65]&&q11[t%11]){ u64 b=isqrt64(t); if(b*b==t){ *steps=st; return f; } } f++; } }
/* ---- hyperbool bit-parallel (4 moduli) ---- */
#define NMOD 4
static const int MODS[NMOD]={64,63,65,11}; static u64 *W[NMOD]; static int step64[NMOD]; static unsigned char *SQ[NMOD];
static void init_bits(){ for(int k=0;k<NMOD;k++){ int l=MODS[k]; SQ[k]=calloc(l,1); for(int i=0;i<l;i++) SQ[k][i*i%l]=1; W[k]=malloc(sizeof(u64)*l); step64[k]=64%l; } }
static u64 hyp_bits(u64 m, long long *steps){
  for(int k=0;k<NMOD;k++){ int l=MODS[k]; unsigned mm=(unsigned)(m%l); unsigned char ok[65];
    for(int r=0;r<l;r++){ int t=(int)(((long)r*r-(long)mm)%l); if(t<0) t+=l; ok[r]=SQ[k][t]; }
    for(int s=0;s<l;s++){ u64 w=0; for(int j=0;j<64;j++) if(ok[(s+j)%l]) w|=1ULL<<j; W[k][s]=w; } }
  u64 s0=isqrt64(m); u64 f0=(s0*s0==m)?s0:s0+1; int sm[NMOD]; for(int k=0;k<NMOD;k++) sm[k]=(int)(f0%MODS[k]);
  long long words=0;
  for(;;){ u64 mask=~0ULL; for(int k=0;k<NMOD;k++) mask&=W[k][sm[k]];
    while(mask){ int j=__builtin_ctzll(mask); mask&=mask-1; u64 f=f0+64*words+j; u64 t=f*f-m; u64 b=isqrt64(t); if(b*b==t){ *steps=64*words+j+1; return f; } }
    words++; for(int k=0;k<NMOD;k++){ int s=sm[k]+step64[k]; if(s>=MODS[k]) s-=MODS[k]; sm[k]=s; } } }
/* ---- proefdeling met wiel 2.3.5 ---- */
static const int WH[8]={4,2,4,2,4,6,2,6};  /* stappen vanaf 7: 7,11,13,17,19,23,29,31,37... */
static u64 trial(u64 m, long long *steps){ long long st=0; if(m%3==0){ *steps=1; return 3; } st++; if(m%5==0){ *steps=2; return 5; } st++;
  u64 d=7; int i=0; while(d*d<=m){ st++; if(m%d==0){ *steps=st; return d; } d+=WH[i]; i=(i+1)&7; } *steps=st; return m; }
/* ---- Brent-rho met Montgomery (22.5) ---- */
static u64 N_, Ninv, R1;
static inline u64 mmul(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*Ninv; u128 mN=(u128)m*N_; u64 lo=(u64)t; u64 c=(lo+(u64)mN)<lo; u64 r=(u64)(t>>64)+(u64)(mN>>64)+c; return r>=N_? r-N_ : r; }
static inline u64 madd(u64 a,u64 b){ u64 s=a+b; if(s>=N_||s<a) s-=N_; return s; }
static u64 to_mont(u64 x){ return (u64)((((u128)(x%N_))<<64)%N_); }
static u64 from_mont(u64 x){ return mmul(x,1); }
static void mont_init(u64 n){ N_=n; u64 inv=1; for(int i=0;i<7;i++) inv*=2-N_*inv; Ninv=(u64)0-inv; R1=((u128)1<<64)%N_; }
static u64 rho(u64 n, long long *it){
  for(u64 c=1;;c++){ mont_init(n); u64 cm=to_mont(c); u64 y=to_mont(2), x=y, ys=y, q=R1, g=1; long r=1; const int m=32;
    do{ x=y; for(long i=0;i<r;i++) y=madd(mmul(y,y),cm); long k=0;
      do{ ys=y; long lim=(m<r-k)?m:(r-k); for(long i=0;i<lim;i++){ y=madd(mmul(y,y),cm); q=mmul(q, x>y?x-y:y-x); } *it+=lim; g=gcd(from_mont(q),n); k+=m; } while(k<r && g==1);
      r*=2; } while(g==1);
    if(g==n){ do{ ys=madd(mmul(ys,ys),cm); g=gcd(from_mont(x>ys?x-ys:ys-x),n); (*it)++; } while(g==1); }
    if(g!=n&&g!=1) return g; }
}
static u64 fsum_chk; static void acc(u64 f){ fsum_chk=fsum_chk*1000003ULL+f; }
int main(){
  init_qr(); init_bits();
  printf("# Ronde 29 idee 5: bodem van de ladder — alle f voor het veld (p<q<1000) en voor alle oneven semipriemen <= N; collectief (spf-zeef) tegen individueel (hyperbool bit-parallel / QR-per-stap, proefdeling met wiel, Brent-rho). 1 kern naast de nice-10 RSA-100-run.\n\n");
  uint32_t Ns[2]={300000,1000000};
  for(int set=0; set<3; set++){
    /* verzamel getallen */
    u64 *ms; size_t cnt=0, cap=0; const char *naam;
    double tz0=now();
    if(set==0){ naam="veld (p<q<1000, 13 861 stippen)"; spf_sieve(1000); cap=14000; ms=malloc(cap*8);
      for(int p=3;p<1000;p++) if(spf[p]==(uint32_t)p) for(int q=p+2;q<1000;q++) if(spf[q]==(uint32_t)q) ms[cnt++]=(u64)p*q; free(spf); spf=0; }
    else { uint32_t N=Ns[set-1]; naam= set==1? "oneven semipriemen <= 3e5":"oneven semipriemen <= 1e6"; spf_sieve(N); cap=200000; ms=malloc(cap*8);
      for(uint32_t m=15;m<=N;m+=2){ uint32_t p=spf[m]; if(p==m) continue; uint32_t q=m/p; if(q<=p||spf[q]!=q) continue; if(cnt==cap){ cap*=2; ms=realloc(ms,cap*8);} ms[cnt++]=m; } }
    double tz1=now();
    /* (A) collectief: spf-zeef tot max m + f-lus */
    u64 mx=ms[cnt-1]; double ta=now(); if(spf) free(spf); spf_sieve((uint32_t)mx); u64 chkA=0; for(size_t i=0;i<cnt;i++){ u64 m=ms[i]; u64 p=spf[m], q=m/p; chkA=chkA*1000003ULL+(p+q)/2; } double tA=now()-ta;
    /* puzzelrijen */
    if(set==1){ int R[7]={15,21,39,65,91,115,209}; printf("controle puzzelrijen (spf): "); for(int i=0;i<7;i++){ u64 p=spf[R[i]]; printf("%d->%llu ",R[i],(unsigned long long)((p+R[i]/p)/2)); } printf("\n"); }
    free(spf); spf=0;
    /* (B) individueel */
    long long stH=0, stHb=0, stT=0, itR=0; u64 chkH=0, chkHb=0, chkT=0, chkR=0; double tH=0,tHb=0,tT=0,tR=0; double worstHb=0;
    double t0=now(); for(size_t i=0;i<cnt;i++){ long long s; u64 f=hyp_old(ms[i],&s); stH+=s; chkH=chkH*1000003ULL+f; } tH=now()-t0;
    t0=now(); for(size_t i=0;i<cnt;i++){ long long s; double tt=now(); u64 f=hyp_bits(ms[i],&s); double dt=now()-tt; if(dt>worstHb) worstHb=dt; stHb+=s; chkHb=chkHb*1000003ULL+f; } tHb=now()-t0;
    t0=now(); for(size_t i=0;i<cnt;i++){ long long s; u64 p=trial(ms[i],&s); stT+=s; chkT=chkT*1000003ULL+(p+ms[i]/p)/2; } tT=now()-t0;
    t0=now(); for(size_t i=0;i<cnt;i++){ long long it=0; u64 g=rho(ms[i],&it); itR+=it; u64 p=g<ms[i]/g?g:ms[i]/g; chkR=chkR*1000003ULL+(p+ms[i]/p)/2; } tR=now()-t0;
    printf("== %s: %zu getallen (verzamelen %.3f s)\n", naam, cnt, tz1-tz0);
    printf("  collectief spf-zeef tot %llu + f-lus:      %8.4f s  = %7.1f ns/f   checksum %llu\n",(unsigned long long)mx,tA,1e9*tA/cnt,(unsigned long long)chkA);
    printf("  hyperbool QR-per-stap:                      %8.4f s  = %7.1f ns/f   stappen gem. %.1f, %.2f ns/stap   %s\n",tH,1e9*tH/cnt,(double)stH/cnt,1e9*tH/stH, chkH==chkA?"ok":"CHECKSUM FOUT");
    printf("  hyperbool bit-parallel (4 moduli):          %8.4f s  = %7.1f ns/f   stappen gem. %.1f, %.3f ns/stap, slechtste getal %.1f us   %s\n",tHb,1e9*tHb/cnt,(double)stHb/cnt,1e9*tHb/stHb,1e6*worstHb, chkHb==chkA?"ok":"CHECKSUM FOUT");
    printf("  proefdeling met wiel 2.3.5:                 %8.4f s  = %7.1f ns/f   delingen gem. %.2f, %.2f ns/deling   %s\n",tT,1e9*tT/cnt,(double)stT/cnt,1e9*tT/stT, chkT==chkA?"ok":"CHECKSUM FOUT");
    printf("  Brent-rho (Montgomery, batch 32):           %8.4f s  = %7.1f ns/f   iteraties gem. %.1f, %.1f ns/it   %s\n",tR,1e9*tR/cnt,(double)itR/cnt,1e9*tR/itR, chkR==chkA?"ok":"CHECKSUM FOUT");
    double best=tHb; const char *bn="hyperbool-bits"; if(tT<best){best=tT;bn="proefdeling";} if(tR<best){best=tR;bn="rho";}
    printf("  beste individuele methode: %s (%.1f ns/f); collectief/individueel = %.2f; kantelpunt Q* = T_zeef / t_best = %.0f vragen (= %.1f %% van de %zu getallen)\n", bn, 1e9*best/cnt, tA/best, tA/(best/cnt), 100.0*tA/best, cnt);
    free(ms);
  }
  return 0; }

/* Ronde 17, idee 8: vermoeden "elke f>=4 heeft priempaar f±b met b^2 < 2f-1" tot f = FMAX (standaard 5e8), bitset-zeef oneven getallen.
   Telt uitzonderingen per decade, laatste uitzondering, grootste eerste b, en vergelijkt met Hardy-Littlewood-heuristiek. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>
static uint64_t *bs; /* bit i = 1 als 2i+1 samengesteld */
#define ISCOMP(n) ((bs[((n)>>1)>>6]>>((((n)>>1))&63))&1ULL)
static inline uint64_t getbits(long idx){ /* 64 bits vanaf bitindex idx (oplopend) */
  long w=idx>>6; int sh=idx&63; uint64_t lo=bs[w]>>sh; return sh? lo | (bs[w+1]<<(64-sh)) : lo; }
static inline uint64_t rev64(uint64_t x){ x=((x>>1)&0x5555555555555555ULL)|((x&0x5555555555555555ULL)<<1); x=((x>>2)&0x3333333333333333ULL)|((x&0x3333333333333333ULL)<<2);
  x=((x>>4)&0x0F0F0F0F0F0F0F0FULL)|((x&0x0F0F0F0F0F0F0F0FULL)<<4); return __builtin_bswap64(x); }
/* kleinste b (juiste pariteit) met f-b en f+b priem, of 0 als geen b<=bmax; woord-parallel (64 kandidaten per stap) */
static inline long eerste_b(long f, long bmax){
  long F0=f>>1; int odd=f&1; /* f even: b=2j-1, idx f-b -> F0-j, f+b -> F0+j-1; f oneven: b=2j, F0-j, F0+j */
  for(long c=0; ; c++){ long jbase=64*c; /* j = jbase+1 .. jbase+64 */
    uint64_t A=rev64(getbits(F0-jbase-64));           /* positie j-1-jbase <-> index F0-j */
    uint64_t B=getbits(odd? F0+jbase+1 : F0+jbase);    /* positie j-1-jbase <-> index F0+j (oneven) of F0+j-1 (even) */
    uint64_t free_=~(A|B);
    if(free_){ long j=jbase+__builtin_ctzll(free_)+1; long b=odd? 2*j : 2*j-1; return (b<=bmax)? b : 0; }
    long bnext = odd? 2*(jbase+65) : 2*(jbase+65)-1; if(bnext>bmax) return 0; }
}
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
int main(int argc,char**argv){
  long FMAX = argc>1 ? atol(argv[1]) : 500000000L;
  long PM = FMAX + (long)sqrt(2.0*FMAX) + 100; double t0=now();
  long nb = (PM>>1)+1; bs=calloc((nb>>6)+2,8); bs[0]|=1; /* 1 samengesteld */
  for(long i=3;i*i<=PM;i+=2) if(!ISCOMP(i)) for(long j=i*i;j<=PM;j+=2*i) bs[(j>>1)>>6] |= 1ULL<<((j>>1)&63);
  double t1=now(); printf("zeef tot %ld: %.2f s\n", PM, t1-t0);
  /* f-afhankelijke Hardy-Littlewood-heuristiek: gegeven f is b toegestaan mod l (3<=l<=L) als b != +-f mod l;
     P(f-b, f+b beide priem | f, b toegestaan) ~ (4/ln^2 f) * prod_{l<=L} 1/(1-1/l)^2 * C2^(>L);  X_f = N_b * 4/ln^2 f * C2^(>L) * prod_l A_l(f),
     A_l(f) = l/(l-1) als l | f, anders l(l-2)/(l-1)^2.  Verwacht aantal uitzonderingen = som_f exp(-X_f) (steekproef f = 0 mod 127 voor f >= 1e4). */
  static const int LL[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47}; const int NL=14; const double C2=0.6601618158;
  double cprod=1; for(int i=0;i<NL;i++){ double l=LL[i]; cprod*= l*(l-2)/((l-1)*(l-1)); } double C2gtL=C2/cprod;
  const double C2x2=1.3203236; /* 2*C_2 */
  long dec[12]={0}, decN[12]={0}; double heur[12]={0}; long exc=0, last=0, lastlist[12]={0}; int nl=0; long maxb=0, maxbf=0;
  long bound=10; int di=0; long bmax=2; /* grootste b met b^2 < 2f-1, incrementeel */
  for(long f=4; f<=FMAX; f++){
    while(f>=bound){ bound*=10; di++; }
    while((bmax+1)*(bmax+1)<2*f-1) bmax++;
    long found=0;
    if(f<2000){ long b=(f&1)?2:1; for(; b<=bmax; b+=2){ if(!ISCOMP(f-b) && !ISCOMP(f+b)){ found=b; break; } }
      if(f>=200){ long g=eerste_b(f,bmax); if(g!=found){ printf("MISMATCH f=%ld scalar %ld woord %ld\n", f, found, g); return 1; } } }
    else found=eerste_b(f,bmax);
    if(!found){ exc++; dec[di]++; last=f; lastlist[nl%12]=f; nl++; }
    else if(found>maxb){ maxb=found; maxbf=f; }
    decN[di]++;
    if(f<10000 || f%127==0){ double Nb=(bmax+ ((f&1)?0:1))/2.0; /* aantal b met juiste pariteit <= bmax */
      double A=1; for(int i=0;i<NL;i++){ double l=LL[i]; A*= (f%LL[i]==0)? l/(l-1) : l*(l-2)/((l-1)*(l-1)); }
      double lf=log((double)f); double X=Nb*4.0/(lf*lf)*C2gtL*A; heur[di] += (f<10000?1.0:127.0)*exp(-X); }
  }
  double t2=now();
  printf("f <= %ld: %ld uitzonderingen, laatste %ld; grootste nodige eerste b = %ld bij f = %ld (grens %.1f); scan %.2f s\n", FMAX, exc, last, maxb, maxbf, sqrt(2.0*maxbf-1), t2-t1);
  printf("per decade [10^i, 10^(i+1)): f-waarden, uitzonderingen, f-afhankelijke HL-verwachting som_f exp(-X_f) (X_f = N_b*4/ln^2 f*C2^(>47)*prod A_l(f))\n");
  long lo=1; for(int i=0;i<=di;i++){ if(decN[i]) printf("  [%ld, %ld): %ld f, %ld uitzonderingen, verwacht %.3g\n", lo, lo*10, decN[i], dec[i], heur[i]); lo*=10; }
  printf("laatste 12 uitzonderingen: "); for(int i=0;i<12&&i<nl;i++) printf("%ld ", lastlist[(nl+i)%12]); printf("\n");
  /* staart: verwachting boven FMAX tot 1e15 via S_f ~ avgw * sqrt(2f)/2 ; avgw uit prefix */
  /* staart: bovengrens met X_min = 4 C2 N_b / ln^2 f (f copriem met alle kleine l), alle f meegeteld */
  double tail=0; for(double lf=log((double)FMAX); lf<log(1e15); lf+=0.001){ double f=exp(lf); double X=4*C2*sqrt(2*f)/2/(lf*lf); tail += exp(-X)*f*0.001; }
  double Xf=4*C2*sqrt(2.0*FMAX)/2/(log((double)FMAX)*log((double)FMAX));
  printf("staart-bovengrens verwacht aantal uitzonderingen in (%ld, 1e15]: %.3g (X_min bij f=%ld is %.1f, exp(-X)=%.2e)\n", FMAX, tail, FMAX, Xf, exp(-Xf));
  printf("totaal %.2f s\n", now()-t0); return 0;
}

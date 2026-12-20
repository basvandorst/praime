/* Ronde 17, idee 10: eerste-stap-wet. N0(X) = #{m = pq <= X, 3 <= p < q priem, f = (p+q)/2 = ceil(sqrt(m))}.
   Equivalent: b^2 <= 2f - 2 (dan (f-1)^2 < m <= f^2). Telling tot 10^12 plus Hardy–Littlewood-heuristiek. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static uint8_t *comp; /* comp[i]=1 als i samengesteld (oneven i), index i */
static void zeef(uint64_t L){ comp = calloc(L+1,1); comp[0]=comp[1]=1; for (uint64_t i=2;i*i<=L;i++) if(!comp[i]) for(uint64_t j=i*i;j<=L;j+=i) comp[j]=1; }
static inline int isp(uint64_t x){ return !comp[x]; }
/* pi(x) voor x tot ~3.4e8 via aparte bitzeef */
static uint64_t pi_tot(uint64_t X){
  uint64_t L=X; uint8_t *c = calloc(L/16+2,1); /* alleen oneven: bit voor (i-1)/2 */
  uint64_t cnt = (X>=2);
  for (uint64_t i=3;i<=L;i+=2){ uint64_t k=(i-1)/2; if (c[k>>3]&(1<<(k&7))) continue; cnt++; if (i*i<=L) for(uint64_t j=i*i;j<=L;j+=2*i){ uint64_t kk=(j-1)/2; c[kk>>3]|=(1<<(kk&7)); } }
  free(c); return cnt;
}
int main(int argc,char**argv){
  double t0=now();
  enum {NX=5}; double XS[NX]={1e8,1e9,1e10,1e11,1e12}; uint64_t N0[NX]={0}, N0b1[NX]={0};
  uint64_t fmax = (uint64_t)ceil(sqrt(1e12))+2; uint64_t L = fmax + (uint64_t)sqrt(2.0*fmax)+10;
  zeef(L);
  /* HL-gewichten w(b) = prod_{l | b, l oneven priem} (l-1)/(l-2) */
  uint64_t bmax=(uint64_t)sqrt(2.0*fmax)+2; double *w = malloc((bmax+1)*sizeof(double));
  for (uint64_t b=1;b<=bmax;b++){ double ww=1; uint64_t x=b; while(!(x&1)) x>>=1; for(uint64_t l=3;l*l<=x;l+=2) if(x%l==0){ ww*=(l-1.0)/(l-2.0); while(x%l==0) x/=l; } if(x>1) ww*=(x-1.0)/(x-2.0); w[b]=ww; }
  const double C2=0.6601618158468696;
  double HL[NX]={0}, CF[NX]={0};
  /* telling */
  uint64_t cnt_dle2_small=0; /* d<=2 met pq<=1e4 wordt in Python gedaan */
  for (uint64_t f=4; f<=fmax; f++){
    double hl_f=0;
    for (uint64_t b=1; b*b <= 2*f-2; b++){
      uint64_t p=f-b, q=f+b; if (p<3) break;
      if (((f+b)&1)==0) continue; /* p,q oneven */
      hl_f += 4*C2*w[b]/(log((double)p)*log((double)q));
      if (isp(p) && isp(q)){
        uint64_t m=p*q; /* controle exacte definitie */
        uint64_t s=(uint64_t)sqrt((double)m); while(s*s>m) s--; while((s+1)*(s+1)<=m) s++; uint64_t cs = (s*s==m)?s:s+1; if (cs!=f){ fprintf(stderr,"definitiefout f=%llu b=%llu\n",(unsigned long long)f,(unsigned long long)b); }
        for (int k=0;k<NX;k++) if ((double)m<=XS[k]){ N0[k]++; if(b==1) N0b1[k]++; }
      }
    }
    for (int k=0;k<NX;k++) if ((double)f*f - (2.0*f-2) <= XS[k]) HL[k]+=hl_f; /* f met m<=X mogelijk */
  }
  for (int k=0;k<NX;k++){ double X=XS[k]; CF[k]= (16.0*sqrt(2.0)/3.0)*pow(X,0.75)/(log(X)*log(X)); }
  printf("X        N0(X) exact   b=1-aandeel   HL-heuristiek (exacte som)  verhouding   gesloten (16sqrt2/3) X^3/4/ln^2 X  verhouding\n");
  for (int k=0;k<NX;k++) printf("%-8.0e %-12llu %-13.3f %-27.0f %-11.4f %-32.0f %.4f\n", XS[k],(unsigned long long)N0[k],(double)N0b1[k]/N0[k],HL[k],N0[k]/HL[k],CF[k],N0[k]/CF[k]);
  /* fit: log(N0 ln^2 X) = log c + e log X */
  double sx=0,sy=0,sxx=0,sxy=0; for(int k=0;k<NX;k++){ double x=log(XS[k]), y=log(N0[k]*log(XS[k])*log(XS[k])); sx+=x; sy+=y; sxx+=x*x; sxy+=x*y; }
  double e=(NX*sxy-sx*sy)/(NX*sxx-sx*sx), lc=(sy-e*sx)/NX;
  printf("Fit N0(X) = c X^e / ln^2 X over 10^8..10^12: e = %.4f (heuristiek 0,75), c = %.3f (gesloten vorm 16sqrt2/3 = %.3f)\n", e, exp(lc), 16*sqrt(2.0)/3);
  /* zonder ln-correctie */
  sx=sy=sxx=sxy=0; for(int k=0;k<NX;k++){ double x=log(XS[k]), y=log((double)N0[k]); sx+=x; sy+=y; sxx+=x*x; sxy+=x*y; }
  double e2=(NX*sxy-sx*sy)/(NX*sxx-sx*sx); printf("Fit zonder ln^2-correctie: N0 ~ X^%.4f\n", e2);
  double t1=now(); printf("Telling tot 10^12 in %.1f s\n", t1-t0);
  /* semipriemen pq<=X, 3<=p<q, exact voor 1e8 en 1e9 */
  for (int k=0;k<2;k++){ double X=XS[k]; uint64_t cnt=0;
    /* som over p van pi(X/p) - pi(p); gebruik zeef tot X/3 */
    uint64_t Lp=(uint64_t)(X/3)+1; uint8_t *c = calloc(Lp/16+2,1);
    for (uint64_t i=3;i*i<=Lp;i+=2){ uint64_t kk=(i-1)/2; if (c[kk>>3]&(1<<(kk&7))) continue; for(uint64_t j=i*i;j<=Lp;j+=2*i){ uint64_t k2=(j-1)/2; c[k2>>3]|=(1<<(k2&7)); } }
    /* prefix pi over oneven getallen tot Lp */
    uint32_t *pi = malloc(((Lp/2)+2)*sizeof(uint32_t)); uint32_t acc=0; pi[0]=0; /* pi[k] = aantal oneven priemen <= 2k+1 */
    for (uint64_t kk=0; kk<=Lp/2; kk++){ uint64_t i=2*kk+1; if (i>=3 && !(c[kk>>3]&(1<<(kk&7)))) acc++; pi[kk]=acc; }
    for (uint64_t p=3; (double)p*p<=X; p+=2){ uint64_t kk=(p-1)/2; if (c[kk>>3]&(1<<(kk&7))) continue; uint64_t up=(uint64_t)(X/p); if (up>Lp) up=Lp; if(!(up&1)) up--; cnt += pi[(up-1)/2] - pi[kk]; }
    printf("X=%.0e: semipriemen pq (3<=p<q) = %llu, fractie eerste-stap N0/#semi = %.3e (1 op %.0f)\n", X,(unsigned long long)cnt, (double)N0[k]/cnt, cnt/(double)N0[k]);
    free(c); free(pi);
  }
  for (int k=2;k<NX;k++){ double X=XS[k]; double est = X*log(log(X))/log(X); printf("X=%.0e: #semi geschat (Landau X lnln X/ln X) ~ %.3e, fractie ~ %.3e\n", X, est, N0[k]/est); }
  printf("Totale looptijd %.1f s\n", now()-t0);
  return 0;
}

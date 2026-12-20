/* Ronde 17, idee 7: formule-census XL. Bottom-up enumeratie van uitdrukkingen in n,
   gededupliceerd op de waardevector over de vijf makerrijen; zoekt 5/5-passers.
   Gebruik: ./r17_07_censusxl [tijdsbudget_s] [max_entries] */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define K 5
static const double NN[K] = {225, 441, 1521, 4225, 8281};
static const double FF[K] = {4, 5, 8, 9, 10};

typedef struct { double v[K]; int32_t a, b; uint8_t op; uint8_t size; } Ent;
static Ent *E; static size_t nE = 0, capE;
static uint32_t *H; static uint64_t HMASK;

static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }

static inline uint64_t canon(double v){
  if (fabs(v) < 1e-12) return 0;
  int e; double m = frexp(v, &e);           /* m in [0.5,1) */
  int64_t q = (int64_t)llround(m * 68719476736.0); /* 2^36 */
  return ((uint64_t)q << 12) ^ (uint64_t)(e + 2048);
}
static inline uint64_t hash5(const double *v, uint64_t *keys){
  uint64_t h = 1469598103934665603ULL;
  for (int i=0;i<K;i++){ keys[i]=canon(v[i]); h ^= keys[i]; h *= 1099511628211ULL; h ^= h>>29; }
  return h;
}
static int same(const Ent *e, const uint64_t *keys){
  for (int i=0;i<K;i++) if (canon(e->v[i]) != keys[i]) return 0; return 1;
}
/* voeg toe als nieuw; retourneert 1 bij nieuw */
static int add(const double *v, int op, int a, int b, int size){
  for (int i=0;i<K;i++){ if (!isfinite(v[i]) || fabs(v[i]) > 1e30) return 0; }
  uint64_t keys[K]; uint64_t h = hash5(v, keys);
  uint64_t pos = h & HMASK;
  while (H[pos]) { if (same(&E[H[pos]-1], keys)) return 0; pos = (pos+1) & HMASK; }
  if (nE >= capE) return -1;
  Ent *e = &E[nE]; memcpy(e->v, v, sizeof(double)*K); e->op=op; e->a=a; e->b=b; e->size=size;
  H[pos] = (uint32_t)(nE+1); nE++;
  return 1;
}
/* ops: 0 leaf n, 1..10 leaf const; unair 20..29; binair 40..45 */
static const char *UN[] = {"sqrt","root4","cbrt","floor","ceil","rnd","ln","sq","cube","inv"};
static const char *BI[] = {"+","-","*","/","mod","pow"};
static double un(int k, double x){
  switch(k){ case 0: return x<0?NAN:sqrt(x); case 1: return x<0?NAN:sqrt(sqrt(x)); case 2: return cbrt(x);
    case 3: return floor(x); case 4: return ceil(x); case 5: return floor(x+0.5); case 6: return x<=0?NAN:log(x);
    case 7: return x*x; case 8: return x*x*x; case 9: return x==0?NAN:1.0/x; } return NAN;
}
static double bi(int k, double x, double y){
  switch(k){ case 0: return x+y; case 1: return x-y; case 2: return x*y; case 3: return y==0?NAN:x/y;
    case 4: { if (y==0) return NAN; double r = x - y*floor(x/y); return r; }
    case 5: { if (fabs(y-floor(y+0.5))>1e-12 || fabs(y)>4 || y==0 || y==1) return NAN;
              if (x<0 && fabs(x-floor(x+0.5))>1e-12) return NAN; return pow(x,y); } } return NAN;
}
static void print(FILE *f, int i){
  Ent *e=&E[i];
  if (e->op==0) fprintf(f,"n"); else if (e->op<=10) fprintf(f,"%d",e->op);
  else if (e->op<40){ fprintf(f,"%s(",UN[e->op-20]); print(f,e->a); fprintf(f,")"); }
  else { int k=e->op-40; if (k>=4){ fprintf(f,"%s(",BI[k]); print(f,e->a); fprintf(f,","); print(f,e->b); fprintf(f,")"); }
         else { fprintf(f,"("); print(f,e->a); fprintf(f," %s ",BI[k]); print(f,e->b); fprintf(f,")"); } }
}
static int nhit(const double *v){ int c=0; for(int i=0;i<K;i++) if (fabs(v[i]-FF[i])<1e-9) c++; return c; }

int main(int argc, char **argv){
  double budget = argc>1 ? atof(argv[1]) : 25.0;
  capE = argc>2 ? (size_t)atol(argv[2]) : 12000000;
  E = malloc(capE*sizeof(Ent)); uint64_t hs = 1; while (hs < capE*2) hs<<=1; HMASK=hs-1; H = calloc(hs, sizeof(uint32_t));
  if(!E||!H){ fprintf(stderr,"geheugen\n"); return 1; }
  double t0 = now();
  size_t start[20], end[20]; /* [size] -> bereik in E */
  /* grootte 1 */
  start[1]=nE;
  { double v[K]; for(int i=0;i<K;i++) v[i]=NN[i]; add(v,0,-1,-1,1);
    for(int c=1;c<=10;c++){ for(int i=0;i<K;i++) v[i]=c; add(v,c,-1,-1,1);} }
  end[1]=nE;
  printf("grootte 1: %zu vectoren\n", end[1]-start[1]);
  long hits4=0; int maxsize=1; double ops_per_s = 0;
  for (int s=2; s<=12; s++){
    /* schat werk */
    double work = (double)(end[s-1]-start[s-1])*10;
    for (int s1=1; s1<=s-2; s1++){ int s2=s-1-s1; work += (double)(end[s1]-start[s1])*(end[s2]-start[s2])*6; }
    double elapsed = now()-t0;
    if (ops_per_s>0 && elapsed + work/ops_per_s > budget){ printf("grootte %d: overgeslagen (geschat %.0f s werk, budget %.0f s)\n", s, work/ops_per_s, budget); break; }
    double ts = now(); start[s]=nE; int full=0; long tried=0;
    for (size_t i=start[s-1]; i<end[s-1] && !full; i++) for (int k=0;k<10;k++){
      double v[K]; for(int j=0;j<K;j++) v[j]=un(k,E[i].v[j]); tried++;
      int r = add(v,20+k,(int)i,-1,s); if (r<0){full=1;break;}
      if (r==1 && nhit(v)==K){ printf("TREFFER 5/5 grootte %d: ", s); print(stdout,(int)nE-1); printf("\n"); }
    }
    for (int s1=1; s1<=s-2 && !full; s1++){ int s2=s-1-s1;
      for (size_t i=start[s1]; i<end[s1] && !full; i++) for (size_t j=start[s2]; j<end[s2] && !full; j++) for (int k=0;k<6;k++){
        if ((k==0||k==2) && s1>s2) continue;             /* commutatief: alleen s1<=s2 */
        if ((k==0||k==2) && s1==s2 && i>j) continue;
        double v[K]; for(int t=0;t<K;t++) v[t]=bi(k,E[i].v[t],E[j].v[t]); tried++;
        int r = add(v,40+k,(int)i,(int)j,s); if (r<0){full=1;break;}
        if (r==1 && nhit(v)==K){ printf("TREFFER 5/5 grootte %d: ", s); print(stdout,(int)nE-1); printf("\n"); }
      }
    }
    end[s]=nE; double dt=now()-ts; ops_per_s = tried/dt;
    long h4=0; for (size_t i=start[s]; i<end[s]; i++) if (nhit(E[i].v)==4) h4++;
    printf("grootte %d: %zu nieuwe vectoren (cumulatief %zu), %ld probeersels, %.1f s, 4/5-passers %ld%s\n", s, end[s]-start[s], nE, tried, dt, h4, full?" [TABEL VOL, onvolledig]":"");
    hits4+=h4; maxsize=s; if (full) break;
  }
  /* streaming-pas voor de eerste overgeslagen grootte: niet opslaan, alleen testen */
  int s = maxsize+1; double ts = now(); long tried=0, h5s=0, h4s=0; int printed=0;
  double v4[64][K]; int n4=0;
  #define CHECK(vv,opc,ii,jj) do{ int c=nhit(vv); if(c==K){h5s++; if(printed<60){printf("TREFFER 5/5 grootte %d (stream): ",s); Ent tmp; memcpy(tmp.v,vv,sizeof(double)*K); tmp.op=opc; tmp.a=ii; tmp.b=jj; tmp.size=s; if(nE<capE){E[nE]=tmp; print(stdout,(int)nE);} printf("\n"); printed++;} } \
    else if(c==4){ int found=0; for(int q=0;q<n4;q++){ int eq=1; for(int t=0;t<K;t++) if(canon(v4[q][t])!=canon(vv[t])) eq=0; if(eq){found=1;break;} } if(!found){ h4s++; if(n4<64){ memcpy(v4[n4],vv,sizeof(double)*K); n4++; printf("  4/5-vector grootte %d (stream): ",s); Ent tmp; memcpy(tmp.v,vv,sizeof(double)*K); tmp.op=opc; tmp.a=ii; tmp.b=jj; tmp.size=s; if(nE<capE){E[nE]=tmp; print(stdout,(int)nE);} printf("  = [%g %g %g %g %g]\n",vv[0],vv[1],vv[2],vv[3],vv[4]); } } } }while(0)
  if (s<=12 && now()-t0 < budget){
    printf("grootte %d: streaming (alleen testen, niet opslaan)\n", s);
    int stop=0;
    for (size_t i=start[s-1]; i<end[s-1] && !stop; i++) for (int k=0;k<10;k++){
      double v[K]; for(int j=0;j<K;j++) v[j]=un(k,E[i].v[j]); tried++; CHECK(v,20+k,(int)i,-1);
      if ((tried & 0xFFFFF)==0 && now()-t0 > budget) {stop=1;break;} }
    for (int s1=1; s1<=s-2 && !stop; s1++){ int s2=s-1-s1;
      for (size_t i=start[s1]; i<end[s1] && !stop; i++) for (size_t j=start[s2]; j<end[s2] && !stop; j++) for (int k=0;k<6;k++){
        if ((k==0||k==2) && s1>s2) continue; if ((k==0||k==2) && s1==s2 && i>j) continue;
        double v[K]; for(int t=0;t<K;t++) v[t]=bi(k,E[i].v[t],E[j].v[t]); tried++; CHECK(v,40+k,(int)i,(int)j);
        if ((tried & 0xFFFFF)==0 && now()-t0 > budget) {stop=1;break;} } }
    printf("grootte %d (stream): %ld probeersels in %.1f s, 5/5-passers %ld, nieuwe 4/5-vectoren %ld%s\n", s, tried, now()-ts, h5s, h4s, stop?" [AFGEBROKEN op tijdsbudget]":"");
  }
  /* 5/5 totaal en lijst van alle 4/5 met kleinste grootte */
  long h5=0; for (size_t i=0;i<nE;i++) if (nhit(E[i].v)==K) h5++;
  printf("Totaal: %zu verschillende vectoren tot grootte %d; 5/5-passers: %ld; 4/5-passers: %ld\n", nE, maxsize, h5, hits4);
  printf("4/5-vectoren (opgeslagen groottes), met voorbeeld:\n");
  for (size_t i=0;i<nE;i++) if (nhit(E[i].v)==4 && E[i].size<=maxsize){ int dup=0; for(size_t j=0;j<i;j++) if(nhit(E[j].v)==4){int eq=1; for(int t=0;t<K;t++) if(canon(E[j].v[t])!=canon(E[i].v[t])) eq=0; if(eq){dup=1;break;}} if(dup) continue; printf("  4/5 g%d  ", E[i].size); print(stdout,(int)i); printf("  = [%g %g %g %g %g]\n",E[i].v[0],E[i].v[1],E[i].v[2],E[i].v[3],E[i].v[4]); }
  printf("Looptijd %.1f s\n", now()-t0);
  return 0;
}

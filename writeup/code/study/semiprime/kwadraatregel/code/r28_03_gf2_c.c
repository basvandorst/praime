/* Ronde 28, idee 3: dichte GF(2)-eliminatie in C met "vier Russen" (M4RI, Bard 2006; bekend): kolomgroepen van 8, tabel van 256 combinaties van
   de pivotrijen, een XOR per rij per groep. Rijen bit-gepakt (uint64), geschiedenis (identiteit) meegevoerd; na afloop zijn de rijen onder de rang nul:
   hun geschiedenis is een afhankelijkheid. gcc -O2 -shared -fPIC -o code/libr28gf2.so code/r28_03_gf2_c.c */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
typedef uint64_t u64;
/* rows: nrows*nw woorden; hist: nrows*nh woorden (init_hist=1: zet identiteit); deps: maxdeps*nh uit. Geeft aantal afhankelijkheden (rijen onder de rang), rank via *prank. */
int gf2_deps(u64 *rows, int nrows, int ncols, int nw, u64 *hist, int nh, int init_hist, u64 *deps, int maxdeps, int *prank)
{
  u64 **R=malloc(sizeof(u64*)*nrows), **H=malloc(sizeof(u64*)*nrows);
  for(int i=0;i<nrows;i++){ R[i]=rows+(size_t)i*nw; H[i]=hist+(size_t)i*nh; if(init_hist){ memset(H[i],0,nh*8); H[i][i>>6]|=1ULL<<(i&63); } }
  u64 *T=malloc(sizeof(u64)*256*(size_t)(nw+nh)); u64 *zero=calloc(nw+nh,8);
  int rank=0;
  for(int col0=0; col0<ncols && rank<nrows; col0+=8){
    int w=col0>>6, sh=col0&63; int kp=0; u64 *P[8], *PH[8]; int pc[8];
    for(int j=0;j<8 && col0+j<ncols && rank<nrows;j++){
      u64 bit=1ULL<<(sh+j);
      int found=-1;
      for(int r=rank;r<nrows;r++){
        if(!(R[r][w]&bit)) continue;
        /* eerst reduceren tegen de eerdere pivots van deze groep; daarna pas kijken of bit c nog staat */
        u64 *row=R[r], *hh=H[r];
        for(int t=0;t<kp;t++){ if(row[w]&(1ULL<<(sh+pc[t]))){ for(int x=0;x<nw;x++) row[x]^=P[t][x]; for(int x=0;x<nh;x++) hh[x]^=PH[t][x]; } }
        if(row[w]&bit){ found=r; break; }
      }
      if(found<0) continue;
      /* swap naar positie rank */
      u64 *tr=R[found]; R[found]=R[rank]; R[rank]=tr; u64 *th=H[found]; H[found]=H[rank]; H[rank]=th;
      u64 *row=R[rank], *hh=H[rank];
      /* de nieuwe kolom uit de eerdere pivotrijen halen (zodat de pivotrijen op de groepkolommen een identiteit vormen) */
      for(int t=0;t<kp;t++){ if(P[t][w]&bit){ for(int x=0;x<nw;x++) P[t][x]^=row[x]; for(int x=0;x<nh;x++) PH[t][x]^=hh[x]; } }
      P[kp]=row; PH[kp]=hh; pc[kp]=j; kp++; rank++;
    }
    if(kp==0) continue;
    /* tabel over alle 8 bitposities: pivot-kolom j -> pivotrij, anders nulrij */
    u64 *Pj[8], *PHj[8]; for(int j=0;j<8;j++){ Pj[j]=zero; PHj[j]=zero; } for(int t=0;t<kp;t++){ Pj[pc[t]]=P[t]; PHj[pc[t]]=PH[t]; }
    int nr=nw; size_t stride=nw+nh;   /* volledige rij: vrije (niet-gepivoteerde) kolommen links van col0 kunnen in pivotrijen bits hebben */
    memset(T,0,stride*8);
    for(int v=1;v<256;v++){ int lb=__builtin_ctz(v); u64 *src=T+(size_t)(v&(v-1))*stride, *dst=T+(size_t)v*stride;
      const u64 *pr=Pj[lb], *ph=PHj[lb];
      for(int x=0;x<nr;x++) dst[x]=src[x]^(pr==zero?0:pr[x]);
      for(int x=0;x<nh;x++) dst[nr+x]=src[nr+x]^(ph==zero?0:ph[x]); }
    /* alle rijen onder de rang reduceren */
    for(int r=rank;r<nrows;r++){ unsigned v=(unsigned)((R[r][w]>>sh)&0xFF); if(!v) continue;
      /* alleen pivotbits tellen: niet-pivotbits mogen blijven; T is daarop nul, dus v mag ongefilterd */
      u64 *row=R[r], *hh=H[r]; const u64 *t=T+(size_t)v*stride;
      for(int x=0;x<nr;x++) row[x]^=t[x]; for(int x=0;x<nh;x++) hh[x]^=t[nr+x]; }
  }
  int nd=0;
  for(int r=rank;r<nrows && nd<maxdeps;r++){ int z=1; for(int x=0;x<nw;x++) if(R[r][x]){ z=0; break; } if(!z) continue; memcpy(deps+(size_t)nd*nh,H[r],nh*8); nd++; }
  *prank=rank; free(R); free(H); free(T); free(zero); return nd;
}

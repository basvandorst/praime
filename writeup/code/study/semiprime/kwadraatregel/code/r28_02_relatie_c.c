/* Ronde 28, idee 2: relatie-opbouw in C. Na process_all (r23_03_resieve.c, hier meegecompileerd) bouwt pack_rels() per geaccepteerde kandidaat de
   volledige relatie: X = |a x + b| als NL limbs (a x + b < N, dus geen modulaire reductie nodig: (ax+b)^2 = a Q (mod N)), de factorvector als
   platte lijst (kolom, exponent)-paren (kolom 0 = teken, kolom i+1 = factorbasispriem i; de q's van a krijgen +1), en de grote priem (1 bij vol).
   Python haalt per relatie alleen nog int.from_bytes en een bytes-slice op. gcc -O2 -shared -fPIC -o code/libr28rel.so code/r28_02_relatie_c.c */
#include "r23_03_resieve.c"
/* b_l: 2b als signed limbs (zoals process_all krijgt); X = |a x + b| = |(2 a x + 2b)| / 2 */
int pack_rels(const int32_t *cand, int nc, int M, const u32 *a_l, const u32 *b2_l, const int32_t *typ, const u64 *f1,
              const int32_t *exps, const int32_t *nexp, int maxe, const int32_t *qi, int nq,
              u32 *X_out, int32_t *pairs_out, int32_t *off_out, u64 *lp_out, int maxrel, int maxpairs)
{
  int nr=0, np=0; off_out[0]=0;
  for(int k=0;k<nc;k++){
    if(typ[k]<0) continue; if(nr>=maxrel) break;
    int64_t x=(int64_t)cand[k]-M; u32 ax=(u32)(x<0?-x:x);
    u32 t[NL]; mul_small(t,a_l,ax); if(x<0) neg_ip(t);     /* a x */
    /* 2 a x + 2b, dan /2 */
    u32 s[NL]; mul_small(s,t,2); add_ip(s,b2_l);
    if(s[NL-1]&0x80000000u) neg_ip(s);
    /* halveren */
    u32 carry=0; for(int i=NL-1;i>=0;i--){ u32 nc_=s[i]&1; s[i]=(s[i]>>1)|(carry<<31); carry=nc_; }
    memcpy(X_out+(size_t)nr*NL, s, NL*4);
    const int32_t *E=exps+(size_t)k*2*maxe; int ne=nexp[k];
    if(np+2*(ne+nq)>maxpairs) break;
    for(int e=0;e<ne;e++){ int idx=E[2*e]; pairs_out[np++]=(idx<0)?0:idx+1; pairs_out[np++]=E[2*e+1]; }
    for(int h=0;h<nq;h++){ pairs_out[np++]=qi[h]+1; pairs_out[np++]=1; }
    lp_out[nr]= typ[k]==0 ? 1 : f1[k];
    nr++; off_out[nr]=np;
  }
  return nr;
}

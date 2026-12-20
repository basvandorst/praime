/* psearch2.c - coset-enumeration search over the full lattice of integer-valued polynomials
 *   P(x) = sum_j b_j C(x,j),  b_j in Z,  window x = 0..N-1.
 * modes:  run   : all N values |P(x)| prime (n-of-n); logs long runs from x=0
 *         count : number of distinct primes |P(x)| among the N values (k-of-N records)
 * Enumeration: Fincke-Pohst ellipsoid  sum_x w_x P(x)^2 <= N*(rms)^2  in binomial basis,
 * outer coefficients restricted (for free) to residue classes mod 2,3,5,7 that admit an
 * admissible completion (tables built from exhaustive enumeration mod p), exact sup-norm
 * interval for b_0, CRT on b_0 for small primes, 128-bit forbidden-residue masks for all
 * primes <= P1, finite evaluation with odd-only prime bitmap.  OpenMP, checkpointing.
 * build: gcc -O3 -march=native -fopenmp -o psearch2 psearch2.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <signal.h>
static void onterm(int sig){ (void)sig; exit(0); }

#define MAXD 10
#define MAXN 1024
#define MAXP 64
typedef long double ld;
typedef __int128 i128;
typedef unsigned __int128 u128;

static int N=59, d=5, nthreads=2, report_k=45, P1=61, mode_count=0, target=0, smallfix=0, budget=0, mindeg=0, strictP=-1, nstrict=0;
static int64_t SCALE=1, SHIFT=0; static int positive=0;   /* tested values are SCALE*P(x)+SHIFT */
static ld Bsup=1e8, R2=0;
static char runname[256]="run";
static uint64_t LIMIT=(1ull<<33);
static double wx[MAXN];
static int64_t BIN[MAXN][MAXD+1];     /* C(x,j) */

/* ---------- primes ---------- */
static uint8_t *bitmap=0;
static void build_bitmap(void){
    uint64_t nb=LIMIT/2; bitmap=malloc(nb/8+1); memset(bitmap,0xff,nb/8+1); bitmap[0]&=~1;
    uint64_t sq=(uint64_t)sqrtl((ld)LIMIT)+1;
    for(uint64_t i=1;2*i+1<=sq;i++){ if(!(bitmap[i>>3]>>(i&7)&1)) continue; uint64_t p=2*i+1;
        for(uint64_t j=p*p/2;j<nb;j+=p) bitmap[j>>3]&=~(1u<<(j&7)); }
}
static inline uint64_t mulmod(uint64_t a,uint64_t b,uint64_t md){ return (uint64_t)((u128)a*b%md); }
static uint64_t powmod(uint64_t a,uint64_t e,uint64_t md){ uint64_t r=1; a%=md; while(e){ if(e&1) r=mulmod(r,a,md); a=mulmod(a,a,md); e>>=1;} return r; }
static int is_prime_mr(uint64_t v){
    if(v<2) return 0;
    static const uint64_t sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
    for(int i=0;i<12;i++){ if(v==sp[i]) return 1; if(v%sp[i]==0) return 0; }
    uint64_t dd=v-1; int s=0; while(!(dd&1)){dd>>=1;s++;}
    static const uint64_t bases[]={2,325,9375,28178,450775,9780504,1795265022};
    for(int i=0;i<7;i++){ uint64_t a=bases[i]%v; if(!a) continue; uint64_t x=powmod(a,dd,v);
        if(x==1||x==v-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,v); if(x==v-1){ok=1;break;} } if(!ok) return 0; }
    return 1;
}
static inline int is_prime(int64_t v){
    uint64_t u = v<0 ? (uint64_t)(-v) : (uint64_t)v;
    if(u<2) return 0; if(!(u&1)) return u==2;
    if(u<LIMIT){ uint64_t i=u>>1; return bitmap[i>>3]>>(i&7)&1; }
    return is_prime_mr(u);
}

/* ---------- small primes ---------- */
static int primes[MAXP], np=0, period[MAXP];  /* period of integer-valued poly of degree<=d mod p */
static int ncrt_max=9;
static int g_tinv[12][512]; static uint8_t g_addq[12][MAXP][64];
static void build_crt_tables(void){ uint64_t Mc=1; for(int i=0;i<ncrt_max&&i<np&&i<12;i++){ int p=primes[i]; uint64_t Mi=Mc%p; int inv=0; for(int t=1;t<p;t++) if((Mi*t)%p==1){inv=t;break;}
  for(int dlt=0;dlt<2*p;dlt++) g_tinv[i][dlt]=(int)(((int64_t)(dlt-p)%p+p)%p*inv%p);
  for(int q=0;q<np;q++){ int pq=primes[q]; int mq=(int)(Mc%pq); for(int t=0;t<p&&t<64;t++) g_addq[i][q][t]=(uint8_t)((mq*t)%pq); }
  Mc*=p; } }

/* ---------- outer admissibility tables for p=2,3,5,7 ---------- */
static const int TP[4]={2,3,5,7};
static uint8_t *tab[4][MAXD+1];       /* tab[t][j][idx(b_{j+1..d} mod p)] = bitmask of allowed b_j mod p */
static int64_t ppow[4][MAXD+2];

static void build_tables(void){
    for(int t=0;t<4;t++){
        int p=TP[t]; ppow[t][0]=1; for(int k=1;k<=d+1;k++) ppow[t][k]=ppow[t][k-1]*p;
        int per=1; while(per<=d) per*=p;            /* C(x,j) mod p for j<=d has period p^ceil(log_p(d+1)) */
        int L=N<per?N:per;
        for(int j=0;j<=d;j++){ tab[t][j]=calloc(ppow[t][d-j],1); }
        /* enumerate all b mod p (odometer), incremental values v[x] = sum b_j C(x,j) mod p */
        if(SCALE%p==0){ for(int j=0;j<=d;j++) memset(tab[t][j],(1u<<p)-1,ppow[t][d-j]); printf("table p=%d: prime divides scale, no constraint\n",p); continue; }
        int *Bm=malloc(sizeof(int)*(d+1)*L);
        for(int j=0;j<=d;j++) for(int x=0;x<L;x++) Bm[j*L+x]=(int)((BIN[x][j]*(SCALE%p))%p);   /* scaled basis */
        int sh=(int)(((SHIFT%p)+p)%p);
        int *v=calloc(L,sizeof(int)); for(int x=0;x<L;x++) v[x]=sh; int c[MAXD+2]={0}; long long tot=ppow[t][d+1]; long long cnt=0;
        for(long long it=0;it<tot;it++){
            int ok=1; for(int x=0;x<L;x++) if(v[x]==0){ok=0;break;}
            if(ok){ cnt++;
                /* b_j = c[j]; for each level j: index of outer tuple (b_{j+1..d}) = sum_{k>j} c[k] p^{k-j-1} */
                long long idx=0; for(int j=d;j>=0;j--){ tab[t][j][idx]|=(uint8_t)(1u<<c[j]); idx=idx*p+c[j]; }
            }
            for(int j=0;j<=d;j++){ c[j]++; for(int x=0;x<L;x++){ v[x]+=Bm[j*L+x]; if(v[x]>=p) v[x]-=p; } if(c[j]<p) break; c[j]=0; }
        }
        printf("table p=%d: admissible classes %lld / %lld (%.3g)\n",p,cnt,tot,(double)cnt/tot); fflush(stdout);
        free(Bm); free(v);
    }
}

/* ---------- ellipsoid ---------- */
static ld Rch[MAXD+1][MAXD+1];
static void setup_ellipsoid(void){
    ld G[MAXD+1][MAXD+1];
    for(int i=0;i<=d;i++) for(int j=0;j<=d;j++){ ld s=0; for(int x=0;x<N;x++) s+=(ld)wx[x]*(ld)BIN[x][i]*(ld)BIN[x][j]; G[i][j]=s; }
    for(int i=0;i<=d;i++) for(int j=0;j<=d;j++) Rch[i][j]=0;
    for(int j=0;j<=d;j++){
        ld s=G[j][j]; for(int k=0;k<j;k++) s-=Rch[k][j]*Rch[k][j];
        if(s<=0){ fprintf(stderr,"Cholesky failed at %d\n",j); exit(1); }
        Rch[j][j]=sqrtl(s);
        for(int i=j+1;i<=d;i++){ ld t=G[j][i]; for(int k=0;k<j;k++) t-=Rch[k][j]*Rch[k][i]; Rch[j][i]=t/Rch[j][j]; }
    }
}

/* ---------- stats / logging ---------- */
typedef struct { uint64_t nodes1, raw, crt_res, masked, fulltests, hist[MAXN+1], calls0, empty0, dead0, lvl[MAXD+2], inner; int best; } stats_t;
static stats_t gst; static FILE *flog,*fhits,*fbest; static double g_tstart=0,g_lastprint=0;
static void flush_stats(stats_t *st,int force){
    #pragma omp critical
    {
        gst.nodes1+=st->nodes1; gst.raw+=st->raw; gst.crt_res+=st->crt_res; gst.masked+=st->masked; gst.fulltests+=st->fulltests; gst.calls0+=st->calls0; gst.empty0+=st->empty0; gst.inner+=st->inner;
        for(int i=0;i<=d+1;i++) gst.lvl[i]+=st->lvl[i];
        for(int i=0;i<=N;i++) gst.hist[i]+=st->hist[i];
        int b=st->best; memset(st,0,sizeof *st); st->best=b;
        double now=omp_get_wtime();
        if(force||now-g_lastprint>20){
            g_lastprint=now; double el=now-g_tstart;
            fprintf(flog,"[%.0fs] nodes1=%llu raw=%.3e crt=%.3e masked=%.3e full=%.3e best=%d raw/s=%.3e\n",el,(unsigned long long)gst.nodes1,(double)gst.raw,(double)gst.crt_res,(double)gst.masked,(double)gst.fulltests,gst.best,(double)gst.raw/el);
            fprintf(flog,"hist:"); for(int i=0;i<=N;i++) if(gst.hist[i]) fprintf(flog," %d:%llu",i,(unsigned long long)gst.hist[i]); fprintf(flog,"\n");
            fprintf(flog,"dbg: calls0=%llu empty0=%llu inner=%llu lvl:",(unsigned long long)gst.calls0,(unsigned long long)gst.empty0,(unsigned long long)gst.inner); for(int i=1;i<=d;i++) fprintf(flog," %d:%llu",i,(unsigned long long)gst.lvl[i]); fprintf(flog,"\n"); fflush(flog);
            printf("[%.0fs] nodes1=%llu raw=%.3e masked=%.3e best=%d raw/s=%.3e\n",el,(unsigned long long)gst.nodes1,(double)gst.raw,(double)gst.masked,gst.best,(double)gst.raw/el); fflush(stdout);
        }
    }
}
static void poly_str(char *buf,const int64_t *b){
    int o=sprintf(buf,"b=[");
    for(int j=d;j>=0;j--) o+=sprintf(buf+o,"%lld%s",(long long)b[j],j?",":"]");
    sprintf(buf+o," (value=%lld*P(x)+%lld, P(x)=sum b_j*C(x,j), j=d..0)",(long long)SCALE,(long long)SHIFT);
}
static int distinct_primes(const int64_t *vals,int cnt){
    /* count distinct |vals| among the prime ones; vals has N entries; non-prime entries are 0 */
    int64_t a[MAXN]; int k=0; for(int x=0;x<N;x++) if(vals[x]) a[k++]=vals[x]<0?-vals[x]:vals[x];
    /* simple O(k^2) distinct count (k<=1000, rare call) */
    int dcnt=0; for(int i=0;i<k;i++){ int dup=0; for(int j=0;j<i;j++) if(a[j]==a[i]){dup=1;break;} if(!dup) dcnt++; }
    return dcnt;
}
static void record(const int64_t *bco,int64_t b0,int score,const int64_t *vals,stats_t *st){
    int64_t b[MAXD+1]; memcpy(b,bco,sizeof(int64_t)*(d+1)); b[0]=b0;
    char buf[1024]; poly_str(buf,b);
    #pragma omp critical
    {
        if(score>st->best) st->best=score; if(score>gst.best) gst.best=score;
        if(score>=report_k){ fprintf(fbest,"score=%d %s\n",score,buf); fflush(fbest); }
        if(score>=target){
            fprintf(fhits,"HIT score=%d N=%d d=%d %s values:",score,N,d,buf);
            for(int x=0;x<N;x++) fprintf(fhits," %lld",(long long)vals[x]); fprintf(fhits,"\n"); fflush(fhits);
            fprintf(flog,"HIT score=%d %s\n",score,buf); fflush(flog);
            printf("*** HIT score=%d %s\n",score,buf); fflush(stdout);
        }
    }
}

/* ---------- level 0 ---------- */
static void level0(const int64_t *b,const int64_t *V,ld lo_e,ld hi_e,stats_t *st){
    st->calls0++; if((st->calls0&4095)==0) flush_stats(st,0);
    int64_t mn=V[0],mx=V[0]; for(int x=1;x<N;x++){ if(V[x]<mn) mn=V[x]; if(V[x]>mx) mx=V[x]; }
    if(st->calls0<=6 && getenv("PDBG")){ fprintf(stderr,"dbg b="); for(int j=d;j>=1;j--) fprintf(stderr,"%lld,",(long long)b[j]); fprintf(stderr," ell=[%Lg,%Lg] sup=[%Lg,%Lg] mn=%lld mx=%lld\n",lo_e,hi_e,-Bsup-mn,Bsup-mx,(long long)mn,(long long)mx); }
    ld lo=-Bsup-mn, hi=Bsup-mx; if(lo_e>lo) lo=lo_e; if(hi_e<hi) hi=hi_e; if(hi<lo){ st->empty0++; return; }
    int64_t L=(int64_t)ceill(lo), H=(int64_t)floorl(hi); if(H<L){ st->empty0++; return; }
    st->nodes1++; st->raw+=(uint64_t)(H-L+1);
    if((st->nodes1&63)==0) flush_stats(st,0);
    /* cnt[i][r] = number of window x with -V(x) == r (mod p_i); uses periodicity */
    static __thread uint8_t *cnt=0; if(!cnt) cnt=malloc(MAXP*256);
    for(int i=0;i<np;i++){
        int p=primes[i]; uint8_t *c=cnt+i*256; memset(c,0,p);
        int per=period[i]; if(per>N) per=N; int q=N/per, rpart=N%per;
        int64_t Ap=((SCALE%p)+p)%p, Ainv=1; for(int t=1;t<p;t++) if((Ap*t)%p==1){Ainv=t;break;}
        int64_t off=((SHIFT%p)+p)%p*Ainv%p;   /* v = A(V+b0)+c == 0  <=>  b0 == -V - c*A^-1 */
        for(int x=0;x<per;x++){ int r=(int)((((-V[x]-off)%p)+p)%p); int add = (x<rpart)? q+1 : q; int nv=c[r]+add; c[r]= nv>255?255:nv; }
    }
    /* CRT depth adapted to the actual interval: include p while M*p*3 <= range */
    int ncrt=0; uint64_t M0=1; { uint64_t range=(uint64_t)(H-L+1); while(ncrt<nstrict && ncrt<ncrt_max && M0*primes[ncrt]<=2*range){ M0*=primes[ncrt]; ncrt++; } if(ncrt==0){ M0=primes[0]; ncrt=1; } }
    /* strict primes: dead if every residue is hit */
    for(int i=0;i<nstrict;i++){ int p=primes[i]; uint8_t *c=cnt+i*256; int any=0; for(int r=0;r<p;r++) if(!c[r]){any=1;break;} if(!any) return; }
    /* strict non-CRT primes get a huge penalty so any hit exceeds the budget */
    for(int i=ncrt;i<nstrict;i++){ int p=primes[i]; uint8_t *c=cnt+i*256; for(int r=0;r<p;r++) if(c[r]) c[r]=250; }
    /* ---- fast CRT: carry residues modulo every sieve prime along with each partial CRT residue ---- */
    typedef struct { uint32_t r; uint8_t res[MAXP]; } crt_t;
    #define CRTCAP (1<<18)
    static __thread crt_t *cA=0,*cB=0; if(!cA){ cA=malloc(sizeof(crt_t)*CRTCAP); cB=malloc(sizeof(crt_t)*CRTCAP); }
    crt_t *cur=cA,*nxt=cB; int ncur=1; cur[0].r=0; for(int q=0;q<np;q++) cur[0].res[q]=0; uint64_t Mc=1;
    for(int i=0;i<ncrt;i++){
        int p=primes[i]; uint8_t *c=cnt+i*256;
        int alw[256],na=0; for(int sres=0;sres<p;sres++) if(!c[sres]) alw[na++]=sres;
        if((long long)ncur*na>CRTCAP){ ncrt=i; break; }
        const int *tinv=g_tinv[i]; const uint8_t (*addq)[64]=g_addq[i];
        int nn=0;
        for(int k=0;k<ncur;k++){
            crt_t *P=&cur[k]; int rp=P->res[i];
            for(int a=0;a<na;a++){
                int t=tinv[alw[a]-rp+p];
                if(nn>=CRTCAP){ fprintf(stderr,"CRT overflow\n"); exit(1); }
                crt_t *Q=&nxt[nn++]; Q->r=(uint32_t)(P->r+Mc*t);
                for(int q=0;q<np;q++){ int v=P->res[q]+addq[q][t]; int pq=primes[q]; Q->res[q]=(uint8_t)(v>=pq?v-pq:v); }
            }
        }
        Mc*=p; crt_t *tmp=cur; cur=nxt; nxt=tmp; ncur=nn; if(!ncur) return;
    }
    st->crt_res+=ncur; M0=Mc;
    int nmask=np-ncrt; int step[MAXP]; for(int i=0;i<nmask;i++) step[i]=(int)(M0%primes[ncrt+i]);
    int64_t vals[MAXN];
    for(int k=0;k<ncur;k++){
        int64_t r=cur[k].r; int64_t t=L-r; int64_t kk = t>=0 ? (t+(int64_t)M0-1)/(int64_t)M0 : -((-t)/(int64_t)M0);
        int64_t b0=r+kk*(int64_t)M0; if(b0>H) continue;
        /* residues of b0 = r + kk*M0 modulo mask primes: res_q + kk*step_q */
        int res[MAXP]; for(int i=0;i<nmask;i++){ int pq=primes[ncrt+i]; int kkm=(int)(((kk%pq)+pq)%pq); int v=cur[k].res[ncrt+i]+(int)((kkm*(int64_t)step[i])%pq); res[i]= v>=pq? v-pq : v; }
        for(;b0<=H;b0+=(int64_t)M0){
            int pen=0; st->inner++;
            for(int i=0;i<nmask;i++){ pen+=cnt[(ncrt+i)*256+res[i]]; if(pen>budget) break; }
            if(pen<=budget){
                st->masked++; st->fulltests++;
                int score;
                if(!mode_count){
                    score=0; for(int x=0;x<N;x++){ int64_t v=SCALE*(V[x]+b0)+SHIFT; vals[x]=v; if((positive&&v<=0)||!is_prime(v)) break; score++; }
                    if(score>=report_k){ int64_t tmpv[MAXN]; for(int x=0;x<N;x++) tmpv[x]= x<score? vals[x] : 0; score=distinct_primes(tmpv,score); }
                }else{
                    score=0; for(int x=0;x<N;x++){ int64_t v=SCALE*(V[x]+b0)+SHIFT; if(is_prime(v)){ vals[x]=v; score++; } else vals[x]=0; }
                    if(score>=report_k) score=distinct_primes(vals,score);
                }
                st->hist[score]++;
                if(score>=report_k) record(b,b0,score,vals,st);
            }
            for(int i=0;i<nmask;i++){ res[i]+=step[i]; if(res[i]>=primes[ncrt+i]) res[i]-=primes[ncrt+i]; }
        }
    }
    if(smallfix){
        /* values equal to +-p (p<=P1) are prime but were sieved out: test b0 = s*p - V(x) explicitly */
        for(int x=0;x<N;x++) for(int i=0;i<np;i++) for(int sgn=-1;sgn<=1;sgn+=2){
            int64_t b0=(int64_t)sgn*primes[i]-V[x]; if(b0<L||b0>H) continue;
            /* dedupe: require (x,i,sgn) to be the first exceptional (value == +-prime<=P1) position for this b0 */
            int first=1; for(int x2=0;x2<=x&&first;x2++){ int64_t v=V[x2]+b0; int64_t av=v<0?-v:v;
                if(av<=P1 && av>=2 && (x2<x || av<primes[i] || (av==primes[i] && v<0 && sgn>0))){ int isp=1; for(int q=2;q*q<=av;q++) if(av%q==0){isp=0;break;} if(isp) first=0; } }
            if(!first) continue;
            st->masked++; st->fulltests++; int score;
            if(!mode_count){ score=0; for(int xx=0;xx<N;xx++){ int64_t v=V[xx]+b0; vals[xx]=v; if(!is_prime(v)) break; score++; }
                if(score==N){ int64_t tmpv[MAXN]; for(int xx=0;xx<N;xx++) tmpv[xx]=vals[xx]; score=distinct_primes(tmpv,N); } }
            else { score=0; for(int xx=0;xx<N;xx++){ int64_t v=V[xx]+b0; if(is_prime(v)){ vals[xx]=v; score++; } else vals[xx]=0; }
                if(score>=report_k) score=distinct_primes(vals,score); }
            st->hist[score]++; if(score>=report_k) record(b,b0,score,vals,st);
        }
    }
}

/* allowed residues mod 210 for level j given outer residues idx[t] */
static int allowed210(int j,const long long *idx,int *out){
    uint8_t m[4]; for(int t=0;t<4;t++){ m[t]=tab[t][j][idx[t]]; if(!m[t]) return 0; }
    int n=0;
    for(int r=0;r<210;r++){ if((m[0]>>(r%2)&1)&&(m[1]>>(r%3)&1)&&(m[2]>>(r%5)&1)&&(m[3]>>(r%7)&1)) out[n++]=r; }
    return n;
}

static void enumerate(int lev,int64_t *b,const ld *partial,ld rem,const int64_t *V,const long long *idx,stats_t *st){
    ld c=partial[lev]/Rch[lev][lev]; ld w=sqrtl(rem>0?rem:0)/Rch[lev][lev];
    ld lo=-c-w-1e-9L, hi=-c+w+1e-9L;
    if(lev==0){ level0(b,V,lo,hi,st); return; }
    st->lvl[lev]++;
    int64_t L=(int64_t)ceill(lo), H=(int64_t)floorl(hi); if(H<L) return;
    if(lev>=2){
        /* necessary condition: |Delta^lev P(x)| <= 2^lev * Bsup, Delta^lev P(x) = b_lev + sum_{k>lev} b_k C(x,k-lev) */
        int64_t wmn=0,wmx=0; int first=1;
        for(int x=0;x+lev<N;x++){ int64_t w=0; for(int k=lev+1;k<=d;k++) w+=b[k]*BIN[x][k-lev]; if(first){wmn=wmx=w;first=0;} else { if(w<wmn) wmn=w; if(w>wmx) wmx=w; } }
        ld bound=ldexpl(Bsup,lev);
        int64_t L2=(int64_t)ceill(-bound-(ld)wmx), H2=(int64_t)floorl(bound-(ld)wmn);
        if(L2>L) L=L2; if(H2<H) H=H2; if(H<L) return;
    }
    if(lev==1){
        /* exact sup feasibility: spread_x (V(x)+b1*x) <= 2*Bsup is convex in b1; shrink [L,H] to the feasible interval */
        #define SPREAD(b1) ({ int64_t _mn=V[0],_mx=V[0]; for(int _x=1;_x<N;_x++){ int64_t _v=V[_x]+(int64_t)(b1)*_x; if(_v<_mn)_mn=_v; if(_v>_mx)_mx=_v; } _mx-_mn; })
        ld lim=2*Bsup;
        /* ternary search for the minimiser */
        int64_t a=L,c=H;
        while(c-a>2){ int64_t m1=a+(c-a)/3, m2=c-(c-a)/3; if(SPREAD(m1)<=SPREAD(m2)) c=m2; else a=m1; }
        int64_t best=a; int64_t bs=SPREAD(a); for(int64_t m=a+1;m<=c;m++){ int64_t sv=SPREAD(m); if(sv<bs){bs=sv;best=m;} }
        if((ld)bs>lim) return;
        /* bisection for left boundary in [L,best] and right boundary in [best,H] */
        int64_t lo1=L,hi1=best; if((ld)SPREAD(L)>lim){ while(hi1-lo1>1){ int64_t m=(lo1+hi1)/2; if((ld)SPREAD(m)>lim) lo1=m; else hi1=m; } L=hi1; }
        int64_t lo2=best,hi2=H; if((ld)SPREAD(H)>lim){ while(hi2-lo2>1){ int64_t m=(lo2+hi2)/2; if((ld)SPREAD(m)>lim) hi2=m; else lo2=m; } H=lo2; }
        if(H<L) return;
        #undef SPREAD
    }
    int allowed[210]; int na=allowed210(lev,idx,allowed); if(!na) return;
    for(int a=0;a<na;a++){
        int r=allowed[a]; int64_t t=L-r; int64_t kk = t>=0 ? (t+209)/210 : -((-t)/210); int64_t bv=r+kk*210;
        for(;bv<=H;bv+=210){
            ld tt=Rch[lev][lev]*bv+partial[lev]; ld rem2=rem-tt*tt; if(rem2<-1e-6L) continue;
            b[lev]=bv;
            ld newpart[MAXD+1]; for(int i=0;i<lev;i++) newpart[i]=partial[i]+Rch[i][lev]*bv;
            int64_t NV[MAXN]; for(int x=0;x<N;x++) NV[x]=V[x]+bv*BIN[x][lev];
            long long nidx[4]; for(int t=0;t<4;t++){ int p=TP[t]; nidx[t]=idx[t]*p+(int)((bv%p+p)%p); }
            enumerate(lev-1,b,newpart,rem2,NV,nidx,st);
        }
    }
}

static void usage(void){
    fprintf(stderr,"usage: psearch2 --N N --d D --Bsup B --rms B2 [--mode run|count] [--P1 61] [--w uniform|edge] [--threads T] [--run NAME] [--limit 2^k] [--report K] [--target T] [--crt K]\n"
                   "       psearch2 --check N 'bd,...,b0'   (binomial-basis coefficients, window x=0..N-1)\n"); exit(1);
}

int main(int argc,char **argv){
    ld rms=0; const char *wmode="uniform"; int limlog=33; int checkmode=0; const char *checkpoly=0; int crtforce=-1;
    for(int i=1;i<argc;i++){
        if(!strcmp(argv[i],"--N")) N=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--d")) d=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--Bsup")) Bsup=strtold(argv[++i],0);
        else if(!strcmp(argv[i],"--rms")) rms=strtold(argv[++i],0);
        else if(!strcmp(argv[i],"--w")) wmode=argv[++i];
        else if(!strcmp(argv[i],"--threads")) nthreads=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--run")) strncpy(runname,argv[++i],255);
        else if(!strcmp(argv[i],"--limit")) limlog=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--report")) report_k=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--target")) target=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--P1")) P1=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--crt")) crtforce=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--smallfix")) smallfix=1;
        else if(!strcmp(argv[i],"--budget")) budget=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--mindeg")) mindeg=1;   /* require b_d != 0 (exact degree d) */
        else if(!strcmp(argv[i],"--strictP")) strictP=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--scale")) SCALE=atoll(argv[++i]);
        else if(!strcmp(argv[i],"--positive")) positive=1;
        else if(!strcmp(argv[i],"--shift")) SHIFT=atoll(argv[++i]);  /* primes <= strictP must have no root; larger ones count against --budget */
        else if(!strcmp(argv[i],"--mode")){ i++; mode_count=!strcmp(argv[i],"count"); }
        else if(!strcmp(argv[i],"--check")){ checkmode=1; N=atoi(argv[++i]); checkpoly=argv[++i]; }
        else usage();
    }
    if(N>MAXN||d>MAXD) usage();
    signal(SIGTERM,onterm); signal(SIGINT,onterm);
    LIMIT=1ull<<limlog; if(rms<=0) rms=Bsup*0.5L; if(!target) target=N;
    for(int x=0;x<N;x++){ BIN[x][0]=1; for(int j=1;j<=d;j++) BIN[x][j]= j>x?0: BIN[x][j-1]*(x-j+1)/j; }

    if(checkmode){
        int64_t b[MAXD+1]; char *s=strdup(checkpoly); int cnt=0; int64_t tmp[MAXD+1]; char *tok=strtok(s,",");
        while(tok){ tmp[cnt++]=atoll(tok); tok=strtok(0,","); } d=cnt-1; for(int j=0;j<=d;j++) b[j]=tmp[d-j];
        for(int x=0;x<N;x++){ BIN[x][0]=1; for(int j=1;j<=d;j++) BIN[x][j]= j>x?0: BIN[x][j-1]*(x-j+1)/j; }
        build_bitmap(); int run=0, cntp=0; int64_t vals[MAXN];
        for(int x=0;x<N;x++){ int64_t v=0; for(int j=0;j<=d;j++) v+=b[j]*BIN[x][j]; v=SCALE*v+SHIFT; int pr=is_prime(v); vals[x]=pr?v:0; cntp+=pr; if(run==x&&pr) run++; printf("x=%3d P=%lld %s\n",x,(long long)v,pr?"prime":"COMPOSITE"); }
        printf("run from 0 = %d, primes among %d values = %d, distinct = %d\n",run,N,cntp,distinct_primes(vals,cntp)); return 0;
    }
    /* primes <= P1 */
    for(int p=2;p<=P1&&np<MAXP;p++){ int ok=1; for(int q=2;q*q<=p;q++) if(p%q==0){ok=0;break;} if(ok && SCALE%p!=0) primes[np++]=p; }
    if(SCALE!=1){ smallfix=0; for(int p=2;p<=61;p++){ int pr=1; for(int q=2;q*q<=p;q++) if(p%q==0){pr=0;break;} if(pr && SCALE%p==0 && SHIFT%p==0){ fprintf(stderr,"shift and scale share prime %d\n",p); return 1; } } }
    if(P1>251){ fprintf(stderr,"P1<=251 required\n"); return 1; }
    for(int i=0;i<np;i++){ int per=1; while(per<=d) per*=primes[i]; period[i]=per; }
    if(strictP<0) strictP = budget>0 ? 13 : P1; if(budget>=250){ fprintf(stderr,"budget must be < 250\n"); return 1; }
    nstrict=0; for(int i=0;i<np;i++) if(primes[i]<=strictP) nstrict=i+1; if(nstrict<1) nstrict=1;
    if(crtforce>=0) ncrt_max=crtforce; if(ncrt_max>12) ncrt_max=12; if(ncrt_max>np) ncrt_max=np;
    build_crt_tables();
    for(int x=0;x<N;x++){ if(!strcmp(wmode,"uniform")) wx[x]=1.0; else { double t=(x-(N-1)/2.0)/(N/2.0); wx[x]=1.0/(1.0+8.0*pow(t,6)); } }
    { ld sw=0; for(int x=0;x<N;x++) sw+=wx[x]; R2=rms*rms*sw; }
    char path[600];
    { snprintf(path,600,"/tmp/prime/runs/%s",runname); char cmd[900]; snprintf(cmd,900,"mkdir -p %s && python3 /tmp/prime/chol.py %d %d %s %s/chol.txt >/dev/null",path,N,d,wmode,path); if(system(cmd)){ fprintf(stderr,"chol.py failed\n"); return 1; }
      snprintf(path,600,"/tmp/prime/runs/%s/chol.txt",runname); FILE *f=fopen(path,"r"); if(!f){ fprintf(stderr,"no chol\n"); return 1; }
      for(int i=0;i<=d;i++) for(int j=0;j<=d;j++){ if(fscanf(f,"%Lf",&Rch[i][j])!=1){ fprintf(stderr,"chol parse\n"); return 1; } } fclose(f); } snprintf(path,600,"/tmp/prime/runs/%s",runname); { char cmd[700]; snprintf(cmd,700,"mkdir -p %s",path); if(system(cmd)){} }
    snprintf(path,600,"/tmp/prime/runs/%s/log.txt",runname); flog=fopen(path,"a");
    snprintf(path,600,"/tmp/prime/runs/%s/hits.txt",runname); fhits=fopen(path,"a");
    snprintf(path,600,"/tmp/prime/runs/%s/best.txt",runname); fbest=fopen(path,"a");
    char donefile[600]; snprintf(donefile,600,"/tmp/prime/runs/%s/done.txt",runname);
    snprintf(path,600,"/tmp/prime/runs/%s/params.txt",runname);
    { FILE *f=fopen(path,"w"); fprintf(f,"N=%d d=%d mode=%s Bsup=%Lg rms=%Lg w=%s P1=%d strictP=%d budget=%d mindeg=%d scale=%lld shift=%lld limit=2^%d report=%d target=%d ncrt_max=%d\n",N,d,mode_count?"count":"run",Bsup,rms,wmode,P1,strictP,budget,mindeg,(long long)SCALE,(long long)SHIFT,limlog,report_k,target,ncrt_max); fclose(f); }
    fprintf(flog,"start N=%d d=%d mode=%s Bsup=%Lg rms=%Lg P1=%d ncrt_max=%d threads=%d\n",N,d,mode_count?"count":"run",Bsup,rms,P1,ncrt_max,nthreads); fflush(flog);
    printf("N=%d d=%d mode=%s Bsup=%Lg rms=%Lg P1=%d  adaptive CRT (max %d primes), %d primes total\n",N,d,mode_count?"count":"run",Bsup,rms,P1,ncrt_max,np); fflush(stdout);
    double t0=omp_get_wtime(); build_tables(); printf("tables in %.1fs\n",omp_get_wtime()-t0); fflush(stdout);
    t0=omp_get_wtime(); build_bitmap(); printf("bitmap 2^%d in %.1fs\n",limlog,omp_get_wtime()-t0); fflush(stdout);

    /* tasks: top level b_d restricted to allowed residues; second level b_{d-1} likewise */
    int coarse=0; typedef struct { int64_t bd,bd1; } task_t; int64_t tcap=1<<20; task_t *tasks=malloc(sizeof(task_t)*tcap); int64_t ntasks=0;
    { ld w=sqrtl(R2)/Rch[d][d]; int64_t Ld=(int64_t)ceill(-w-1e-9L), Hd=(int64_t)floorl(w+1e-9L);
      long long idx0[4]={0,0,0,0}; int al[210]; int na=allowed210(d,idx0,al);
      for(int a=0;a<na;a++){ int r=al[a]; int64_t t=Ld-r; int64_t kk=t>=0?(t+209)/210:-((-t)/210);
        for(int64_t bd=r+kk*210;bd<=Hd;bd+=210){
          ld tt=Rch[d][d]*bd; ld rem=R2-tt*tt; if(rem<0) continue;
          long long idx1[4]; for(int t2=0;t2<4;t2++) idx1[t2]=(bd%TP[t2]+TP[t2])%TP[t2];
          int al1[210]; int na1=allowed210(d-1,idx1,al1);
          ld part=Rch[d-1][d]*bd; ld c=part/Rch[d-1][d-1]; ld ww=sqrtl(rem)/Rch[d-1][d-1];
          int64_t L1=(int64_t)ceill(-c-ww-1e-9L), H1=(int64_t)floorl(-c+ww+1e-9L);
          for(int a1=0;a1<na1;a1++){ int r1=al1[a1]; int64_t t1=L1-r1; int64_t k1=t1>=0?(t1+209)/210:-((-t1)/210);
            for(int64_t b1=r1+k1*210;b1<=H1;b1+=210){ if(ntasks>=tcap){ tcap*=2; tasks=realloc(tasks,sizeof(task_t)*tcap); if(!tasks){fprintf(stderr,"task alloc\n"); return 1;} } tasks[ntasks].bd=bd; tasks[ntasks].bd1=b1; ntasks++; } }
        } }
      printf("b_d in [%lld,%lld]; %lld tasks\n",(long long)Ld,(long long)Hd,(long long)ntasks); fflush(stdout);
      if(ntasks>100000){ /* too fine: use one task per b_d value */
        ntasks=0; for(int a=0;a<na;a++){ int r=al[a]; int64_t t=Ld-r; int64_t kk=t>=0?(t+209)/210:-((-t)/210);
          for(int64_t bd=r+kk*210;bd<=Hd;bd+=210){ ld tt=Rch[d][d]*bd; if(R2-tt*tt<0) continue; tasks[ntasks].bd=bd; tasks[ntasks].bd1=INT64_MIN; ntasks++; } }
        coarse=1; printf("coarse tasks: %lld (one per b_d)\n",(long long)ntasks); fflush(stdout); } }
    uint8_t *donebits=calloc(ntasks/8+1,1);
    { FILE *f=fopen(donefile,"r"); long long id,nd=0; if(f){ while(fscanf(f,"%lld",&id)==1){ if(id>=0&&id<ntasks){ donebits[id>>3]|=1<<(id&7); nd++; } } fclose(f);} printf("%lld tasks already done\n",nd); fflush(stdout); }
    FILE *fdone=fopen(donefile,"a");
    omp_set_num_threads(nthreads); g_tstart=omp_get_wtime(); g_lastprint=g_tstart; int64_t completed=0;
    #pragma omp parallel
    {
        stats_t st; memset(&st,0,sizeof st);
        #pragma omp for schedule(dynamic,1)
        for(int64_t ti=0;ti<ntasks;ti++){
            if(donebits[ti>>3]>>(ti&7)&1) continue;
            if(mindeg && tasks[ti].bd==0){
                #pragma omp critical
                { fprintf(fdone,"%lld\n",(long long)ti); fflush(fdone); completed++; }
                continue; }
            int64_t b[MAXD+1]={0}; b[d]=tasks[ti].bd;
            ld partial[MAXD+1]; for(int i=0;i<=d;i++) partial[i]=0;
            ld t=Rch[d][d]*b[d]; ld rem=R2-t*t; for(int i=0;i<d;i++) partial[i]+=Rch[i][d]*b[d];
            int64_t V[MAXN]; long long idx[4];
            if(coarse){
                for(int x=0;x<N;x++) V[x]=b[d]*BIN[x][d];
                for(int t2=0;t2<4;t2++){ int p=TP[t2]; idx[t2]=((b[d]%p+p)%p); }
                enumerate(d-1,b,partial,rem,V,idx,&st);
            } else {
                b[d-1]=tasks[ti].bd1;
                ld t1=Rch[d-1][d-1]*b[d-1]+partial[d-1]; rem-=t1*t1; if(rem<0) rem=0; for(int i=0;i<d-1;i++) partial[i]+=Rch[i][d-1]*b[d-1];
                for(int x=0;x<N;x++) V[x]=b[d]*BIN[x][d]+b[d-1]*BIN[x][d-1];
                for(int t2=0;t2<4;t2++){ int p=TP[t2]; idx[t2]=((b[d]%p+p)%p)*p+((b[d-1]%p+p)%p); }
                if(d-2>=0) enumerate(d-2,b,partial,rem,V,idx,&st);
            }
            flush_stats(&st,0);
            #pragma omp critical
            { fprintf(fdone,"%lld\n",(long long)ti); fflush(fdone); completed++; if(ntasks<=2000 || completed%1000==0) { fprintf(flog,"task %lld done (%lld/%lld) best=%d\n",(long long)ti,(long long)completed,(long long)ntasks,gst.best); fflush(flog); } }
        }
        flush_stats(&st,1);
    }
    double el=omp_get_wtime()-g_tstart;
    fprintf(flog,"DONE [%.0fs] nodes1=%llu raw=%.3e crt=%.3e masked=%.3e full=%.3e best=%d\n",el,(unsigned long long)gst.nodes1,(double)gst.raw,(double)gst.crt_res,(double)gst.masked,(double)gst.fulltests,gst.best);
    fprintf(flog,"hist:"); for(int i=0;i<=N;i++) if(gst.hist[i]) fprintf(flog," %d:%llu",i,(unsigned long long)gst.hist[i]); fprintf(flog,"\n"); fclose(flog);
    printf("DONE [%.0fs] raw=%.3e masked=%.3e full=%.3e best=%d\n",el,(double)gst.raw,(double)gst.masked,(double)gst.fulltests,gst.best);
    printf("hist:"); for(int i=0;i<=N;i++) if(gst.hist[i]) printf(" %d:%llu",i,(unsigned long long)gst.hist[i]); printf("\n");
    return 0;
}

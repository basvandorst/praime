/* psearch.c - search for integer-coefficient polynomials Q (degree d) such that
 * P(x)=Q(x)/m takes n consecutive prime values (in absolute value) on x=0..n-1.
 *
 * Enumeration: Fincke-Pohst over the ellipsoid  sum_x w_x Q(x)^2 <= R^2  in the
 * centred monomial basis y=x-c, exact sup-norm interval for q_0, then
 * CRT prefilter on q_0 for the small primes + 64-bit forbidden-residue masks for
 * all remaining primes <= n (and p^(a+1) for p|m), then finite evaluation with an
 * odd-only prime bitmap / Miller-Rabin.  OpenMP over (q_d,q_{d-1}) tasks,
 * checkpoint file so a run can be resumed.
 *
 * build: gcc -O3 -march=native -fopenmp -o psearch psearch.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

#define MAXD 12
#define MAXN 128
#define MAXP 24           /* primes <= 89 */
typedef long double ld;
typedef __int128 i128;

static int n=59, d=5, m=1, nthreads=2, report_k=45;
static long double Bsup=1e8, R2=0;   /* ellipsoid radius^2 */
static char runname[256]="run";
static uint64_t LIMIT=(1ull<<33);
static double wx[MAXN];               /* ellipsoid weights per window point */
static int c0;                        /* centre offset: y = x - c0 */

/* ---------- primes ---------- */
static uint8_t *bitmap=0;             /* bit i -> 2i+1 is prime */
static void build_bitmap(void){
    uint64_t nb=LIMIT/2;              /* number of odd numbers < LIMIT */
    bitmap=malloc(nb/8+1); memset(bitmap,0xff,nb/8+1);
    bitmap[0]&=~1;                    /* 1 is not prime */
    uint64_t sq=(uint64_t)sqrtl((ld)LIMIT)+1;
    for(uint64_t i=1;2*i+1<=sq;i++){
        if(!(bitmap[i>>3]>>(i&7)&1)) continue;
        uint64_t p=2*i+1;
        for(uint64_t j=p*p/2;j<nb;j+=p) bitmap[j>>3]&=~(1u<<(j&7));
    }
}
static inline uint64_t mulmod(uint64_t a,uint64_t b,uint64_t md){ return (uint64_t)((i128)a*b%md); }
static uint64_t powmod(uint64_t a,uint64_t e,uint64_t md){ uint64_t r=1; a%=md; while(e){ if(e&1) r=mulmod(r,a,md); a=mulmod(a,a,md); e>>=1;} return r; }
static int is_prime_mr(uint64_t v){
    if(v<2) return 0;
    static const uint64_t sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
    for(int i=0;i<12;i++){ if(v==sp[i]) return 1; if(v%sp[i]==0) return 0; }
    uint64_t dd=v-1; int s=0; while(!(dd&1)){dd>>=1;s++;}
    static const uint64_t bases[]={2,325,9375,28178,450775,9780504,1795265022};
    for(int i=0;i<7;i++){
        uint64_t a=bases[i]%v; if(a==0) continue;
        uint64_t x=powmod(a,dd,v);
        if(x==1||x==v-1) continue;
        int ok=0;
        for(int r=1;r<s;r++){ x=mulmod(x,x,v); if(x==v-1){ok=1;break;} }
        if(!ok) return 0;
    }
    return 1;
}
static inline int is_prime(int64_t v){
    uint64_t u = v<0 ? (uint64_t)(-v) : (uint64_t)v;
    if(u<2) return 0;
    if(!(u&1)) return u==2;
    if(u<LIMIT){ uint64_t i=u>>1; return bitmap[i>>3]>>(i&7)&1; }
    return is_prime_mr(u);
}

/* ---------- small primes / moduli for the sieve ---------- */
static int primes[MAXP], np=0;        /* all primes <= n (at least up to 61) */
static int pa[MAXP];                  /* p^a with p^a || m (a may be 0) */
static int pmod[MAXP];                /* modulus used for the mask: p^(a+1) */
static int ncrt=0;                    /* first ncrt moduli go into the CRT */
static uint64_t M0=1;                 /* CRT modulus */

/* ---------- ellipsoid (Fincke-Pohst) ---------- */
static ld Rch[MAXD+1][MAXD+1];        /* upper-triangular Cholesky factor of Gram */

static void setup_ellipsoid(void){
    ld G[MAXD+1][MAXD+1];
    for(int i=0;i<=d;i++) for(int j=0;j<=d;j++){
        ld s=0;
        for(int x=0;x<n;x++){ ld y=x-c0; s+= (ld)wx[x]*powl(y,i+j); }
        G[i][j]=s;
    }
    /* Cholesky G = R^T R, R upper triangular */
    for(int i=0;i<=d;i++) for(int j=0;j<=d;j++) Rch[i][j]=0;
    for(int j=0;j<=d;j++){
        ld s=G[j][j]; for(int k=0;k<j;k++) s-=Rch[k][j]*Rch[k][j];
        if(s<=0){ fprintf(stderr,"Cholesky failed at %d (s=%Lg)\n",j,s); exit(1); }
        Rch[j][j]=sqrtl(s);
        for(int i=j+1;i<=d;i++){
            ld t=G[j][i]; for(int k=0;k<j;k++) t-=Rch[k][j]*Rch[k][i];
            Rch[j][i]=t/Rch[j][j];
        }
    }
}

/* ---------- statistics ---------- */
typedef struct { uint64_t nodes1, raw, crt_res, masked, fulltests, hist[MAXN+1]; int best; } stats_t;
static stats_t gst; 
static FILE *flog, *fhits, *fbest;
static double g_tstart=0, g_lastprint=0;
static void flush_stats(stats_t *st,int force){
    #pragma omp critical
    {
        gst.nodes1+=st->nodes1; gst.raw+=st->raw; gst.crt_res+=st->crt_res; gst.masked+=st->masked; gst.fulltests+=st->fulltests;
        for(int i=0;i<=n;i++) gst.hist[i]+=st->hist[i];
        int b=st->best; memset(st,0,sizeof *st); st->best=b;
        double now=omp_get_wtime();
        if(force || now-g_lastprint>15){
            g_lastprint=now; double el=now-g_tstart;
            fprintf(flog,"[%.0fs] nodes1=%llu raw=%.3e crt=%.3e masked=%.3e full=%.3e best=%d raw/s=%.3e masked/s=%.3e\n",el,(unsigned long long)gst.nodes1,(double)gst.raw,(double)gst.crt_res,(double)gst.masked,(double)gst.fulltests,gst.best,(double)gst.raw/el,(double)gst.masked/el);
            fprintf(flog,"hist:"); for(int i=0;i<=n;i++) if(gst.hist[i]) fprintf(flog," %d:%llu",i,(unsigned long long)gst.hist[i]); fprintf(flog,"\n"); fflush(flog);
            printf("[%.0fs] nodes1=%llu raw=%.3e masked=%.3e full=%.3e best=%d raw/s=%.3e\n",el,(unsigned long long)gst.nodes1,(double)gst.raw,(double)gst.masked,(double)gst.fulltests,gst.best,(double)gst.raw/el); fflush(stdout);
        }
    }
}

static void poly_str(char *buf,const int64_t *q){   /* q[j] coefficient of y^j, y=x-c0 */
    int o=sprintf(buf,"m=%d c=%d q(y)=[",m,c0);
    for(int j=d;j>=0;j--) o+=sprintf(buf+o,"%lld%s",(long long)q[j],j?",":"]");
}

/* full test of one candidate: v[x] = (Qstar[x]+q0)/m */
static inline int full_test(const int64_t *Qstar,int64_t q0,int64_t *vals){
    int run=0;
    for(int x=0;x<n;x++){
        int64_t v=(Qstar[x]+q0)/m; vals[x]=v;
        if(!is_prime(v)) break;
        run++;
    }
    return run;
}

static void record(const int64_t *qco,int64_t q0,int run,int64_t *vals,stats_t *st){
    int64_t q[MAXD+1]; memcpy(q,qco,sizeof(int64_t)*(d+1)); q[0]=q0;
    char buf[1024]; poly_str(buf,q);
    #pragma omp critical
    {
        if(run>st->best) st->best=run;
        if(run>gst.best){ gst.best=run; }
        if(run>=report_k){
            fprintf(fbest,"run=%d %s values:",run,buf);
            for(int x=0;x<run;x++) fprintf(fbest," %lld",(long long)vals[x]);
            fprintf(fbest,"\n"); fflush(fbest);
        }
        if(run>=n){
            /* distinctness */
            int distinct=1;
            for(int i=0;i<n&&distinct;i++) for(int j=i+1;j<n;j++){
                int64_t a=vals[i]<0?-vals[i]:vals[i], b=vals[j]<0?-vals[j]:vals[j];
                if(a==b){distinct=0;break;}
            }
            fprintf(fhits,"HIT n=%d distinct=%d %s\n",n,distinct,buf); fflush(fhits);
            fprintf(flog,"HIT n=%d distinct=%d %s\n",n,distinct,buf); fflush(flog);
            printf("*** HIT n=%d distinct=%d %s\n",n,distinct,buf); fflush(stdout);
        }
    }
}

/* ---------- level-1 node: q_1..q_d fixed; handle q_0 ---------- */
static void level0(const int64_t *q,const int64_t *Qstar,ld lo_e,ld hi_e,stats_t *st){
    /* exact sup-norm interval */
    int64_t mn=Qstar[0],mx=Qstar[0];
    for(int x=1;x<n;x++){ if(Qstar[x]<mn) mn=Qstar[x]; if(Qstar[x]>mx) mx=Qstar[x]; }
    ld mB=(ld)m*Bsup;
    ld lo=-mB-mn, hi=mB-mx;
    if(lo_e>lo) lo=lo_e; if(hi_e<hi) hi=hi_e;
    if(hi<lo) return;
    int64_t L=(int64_t)ceill(lo), H=(int64_t)floorl(hi);
    if(H<L) return;
    st->nodes1++; st->raw+=(uint64_t)(H-L+1);
    if((st->nodes1&1023)==0) flush_stats(st,0);

    /* forbidden-residue masks; for p|m first the consistency mod p^a */
    uint64_t forb[MAXP]; 
    for(int i=0;i<np;i++){
        int p=primes[i], pm=pmod[i], pA=pa[i];
        uint64_t f=0;
        if(pA>1){
            /* need (Qstar[x]+q0) == 0 mod pA for all x : Qstar must be constant mod pA */
            int r0=(int)(((Qstar[0])%pA+pA)%pA);
            for(int x=1;x<n;x++){ int r=(int)((Qstar[x]%pA+pA)%pA); if(r!=r0) return; }
            /* allowed q0 mod pm: q0 == -r0 mod pA  but q0 != -Qstar[x] mod pm */
            uint64_t allow=0;
            for(int r=0;r<pm;r++) if(((r+r0)%pA)==0) allow|=1ull<<r;
            for(int x=0;x<n;x++){ int r=(int)(((-Qstar[x])%pm+pm)%pm); allow&=~(1ull<<r); }
            if(!allow) return;
            f=~allow & ((pm==64)?~0ull:((1ull<<pm)-1));
        }else{
            for(int x=0;x<n;x++){ int r=(int)(((-Qstar[x])%pm+pm)%pm); f|=1ull<<r; }
            if(f==((pm==64)?~0ull:((1ull<<pm)-1))) return;
        }
        forb[i]=f;
    }
    /* CRT over first ncrt moduli */
    static __thread uint32_t *resA=0,*resB=0;
    if(!resA){ resA=malloc(sizeof(uint32_t)<<20); resB=malloc(sizeof(uint32_t)<<20); }
    uint32_t *cur=resA,*nxt=resB; int ncur=1; cur[0]=0; uint64_t Mc=1;
    for(int i=0;i<ncrt;i++){
        int pm=pmod[i]; int nn=0;
        /* inverse of Mc mod pm */
        uint64_t Mi=Mc%pm; int inv=0; for(int t=0;t<pm;t++) if((Mi*t)%pm==1){inv=t;break;}
        /* if Mc shares factor with pm this would fail; moduli are coprime */
        for(int k=0;k<ncur;k++){
            uint64_t r=cur[k];
            int rp=(int)(r%pm);
            for(int s=0;s<pm;s++){
                if(forb[i]>>s&1) continue;
                /* want R == r mod Mc, R == s mod pm : R = r + Mc*t, t = (s-rp)*inv mod pm */
                int t=(int)(((int64_t)(s-rp)%pm+pm)%pm*inv%pm);
                if(nn>=(1<<20)){ fprintf(stderr,"CRT overflow\n"); exit(1);} 
                nxt[nn++]=(uint32_t)(r+Mc*t);
            }
        }
        Mc*=pm; uint32_t *tmp=cur; cur=nxt; nxt=tmp; ncur=nn;
        if(ncur==0) return;
    }
    st->crt_res+=ncur;
    /* mask primes: indices ncrt..np-1 */
    int nmask=np-ncrt; int step[MAXP]; 
    for(int i=0;i<nmask;i++) step[i]=(int)(M0%pmod[ncrt+i]);
    int64_t vals[MAXN];
    for(int k=0;k<ncur;k++){
        int64_t r=cur[k];
        /* first q0 >= L with q0 == r mod M0 */
        int64_t t=L-r; int64_t kk = t>=0 ? (t+(int64_t)M0-1)/(int64_t)M0 : -((-t)/(int64_t)M0);
        int64_t q0=r+kk*(int64_t)M0;
        if(q0>H) continue;
        int res[MAXP];
        for(int i=0;i<nmask;i++){ int pm=pmod[ncrt+i]; res[i]=(int)((q0%pm+pm)%pm); }
        for(;q0<=H;q0+=(int64_t)M0){
            int ok=1;
            for(int i=0;i<nmask;i++){ if(forb[ncrt+i]>>res[i]&1){ok=0;break;} }
            if(ok){
                st->masked++;
                int run=full_test(Qstar,q0,vals);
                st->fulltests++; st->hist[run]++;
                if(run>=report_k) record(q,q0,run,vals,st);
            }
            for(int i=0;i<nmask;i++){ res[i]+=step[i]; if(res[i]>=pmod[ncrt+i]) res[i]-=pmod[ncrt+i]; }
        }
    }
}

/* recursive Fincke-Pohst from level d down to 1; level 0 handled by level0() */
static void enumerate(int lev,int64_t *q,ld *partial /* partial[i] = sum_{j>i} R[i][j] q_j */,ld rem,int64_t *V /* V[x] = sum_{j>lev} q_j y^j */,stats_t *st){
    /* interval for q_lev */
    ld c=partial[lev]/Rch[lev][lev];
    ld w=sqrtl(rem>0?rem:0)/Rch[lev][lev];
    ld lo=-c-w-1e-9L, hi=-c+w+1e-9L;
    int64_t L=(int64_t)ceill(lo), H=(int64_t)floorl(hi);
    if(lev==0){ level0(q,V,lo,hi,st); return; }
    if(H<L) return;
    /* mod-m consistency pruning at level 1: Q(x)=q0+q1*y+V(x) must be 0 mod pa for p|m */
    for(int64_t qv=L;qv<=H;qv++){
        q[lev]=qv;
        ld t=Rch[lev][lev]*qv+partial[lev];
        ld rem2=rem-t*t;
        if(rem2<-1e-6L) continue;
        /* update partial sums for lower levels */
        ld newpart[MAXD+1];
        for(int i=0;i<lev;i++) newpart[i]=partial[i]+Rch[i][lev]*qv;
        /* update values */
        int64_t NV[MAXN];
        for(int x=0;x<n;x++){ int64_t y=x-c0; int64_t yp=1; for(int j=0;j<lev;j++) yp*=y; NV[x]=V[x]+qv*yp; }
        if(lev==1 && m>1){
            /* quick check: NV must be constant mod pa for each p|m (q0 shifts all equally) */
            int bad=0;
            for(int i=0;i<np&&!bad;i++){ int pA=pa[i]; if(pA==1) continue;
                int r0=(int)((NV[0]%pA+pA)%pA);
                for(int x=1;x<n;x++){ if((int)((NV[x]%pA+pA)%pA)!=r0){bad=1;break;} } }
            if(bad) continue;
        }
        enumerate(lev-1,q,newpart,rem2,NV,st);
    }
}

/* ---------- checkpoint ---------- */
static char donefile[512]; 
static uint8_t *donebits=0; static int64_t ntasks=0;

static void usage(void){
    fprintf(stderr,"usage: psearch --n N --d D --m M --Bsup B --rms B2 [--w uniform|edge] [--threads T] [--run NAME] [--limit 2^k] [--report K]\n"
                   "       psearch --check N 'm:c:qd,...,q0'   (q are coefficients in y=x-c)\n");
    exit(1);
}

int main(int argc,char **argv){
    ld rms=0; const char *wmode="uniform"; int limlog=33; int checkmode=0; const char *checkpoly=0;
    for(int i=1;i<argc;i++){
        if(!strcmp(argv[i],"--n")) n=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--d")) d=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--m")) m=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--Bsup")) Bsup=strtold(argv[++i],0);
        else if(!strcmp(argv[i],"--rms")) rms=strtold(argv[++i],0);
        else if(!strcmp(argv[i],"--w")) wmode=argv[++i];
        else if(!strcmp(argv[i],"--threads")) nthreads=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--run")) strncpy(runname,argv[++i],255);
        else if(!strcmp(argv[i],"--limit")) limlog=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--report")) report_k=atoi(argv[++i]);
        else if(!strcmp(argv[i],"--check")){ checkmode=1; n=atoi(argv[++i]); checkpoly=argv[++i]; }
        else usage();
    }
    if(n>MAXN||d>MAXD) usage();
    LIMIT=1ull<<limlog;
    c0=(n-1)/2;
    if(rms<=0) rms=Bsup*0.5L;

    if(checkmode){
        /* parse m:c:coeffs (highest first) */
        int64_t q[MAXD+1]; int mm,cc; char *s=strdup(checkpoly); 
        mm=atoi(strtok(s,":")); cc=atoi(strtok(0,":")); char *rest=strtok(0,":");
        int cnt=0; int64_t tmp[MAXD+1]; char *tok=strtok(rest,",");
        while(tok){ tmp[cnt++]=atoll(tok); tok=strtok(0,","); }
        d=cnt-1; for(int j=0;j<=d;j++) q[j]=tmp[d-j]; m=mm; c0=cc;
        build_bitmap();
        int run=0; long double ssum=0; int64_t sup=0;
        printf("checking m=%d c=%d d=%d over x=0..%d\n",m,c0,d,n-1);
        for(int x=0;x<n;x++){
            i128 v=0; int64_t y=x-c0; for(int j=d;j>=0;j--) v=v*y+q[j];
            if(v%m){ printf("x=%d: not integer\n",x); break; }
            int64_t pv=(int64_t)(v/m); int pr=is_prime(pv);
            printf("x=%3d  P=%lld %s\n",x,(long long)pv,pr?"prime":"COMPOSITE");
            if(!pr) break; run++;
            int64_t a=pv<0?-pv:pv; ssum+=(ld)a*a; if(a>sup) sup=a;
        }
        printf("run=%d  rms=%.3Lg  sup=%lld\n",run,sqrtl(ssum/(run?run:1)),(long long)sup);
        return 0;
    }

    /* primes <= max(n,61) */
    int pmax=n>61?n:61;
    for(int p=2;p<=pmax;p++){ int ok=1; for(int q=2;q*q<=p;q++) if(p%q==0){ok=0;break;} if(ok&&np<MAXP) primes[np++]=p; }
    for(int i=0;i<np;i++){ int p=primes[i], a=1; int mm=m; while(mm%p==0){mm/=p;a*=p;} pa[i]=a; pmod[i]=a*p;
        if(pmod[i]>64){ fprintf(stderr,"p^(a+1)=%d > 64 unsupported\n",pmod[i]); return 1; } }
    { int mm=m; for(int i=0;i<np;i++){ while(mm%primes[i]==0) mm/=primes[i]; } if(mm!=1){ fprintf(stderr,"m must be 7-smooth-ish\n"); return 1; } }
    /* choose CRT moduli: product <= raw range / 16 roughly; raw range ~ 2 m Bsup */
    { ld range=2*(ld)m*Bsup; M0=1; ncrt=0; while(ncrt<np && (ld)M0*pmod[ncrt]*16 <= range && (ld)M0*pmod[ncrt] < 4e9L){ M0*=pmod[ncrt]; ncrt++; } }

    for(int x=0;x<n;x++){
        if(!strcmp(wmode,"uniform")) wx[x]=1.0;
        else if(!strcmp(wmode,"edge")){ double t=(x-c0)/(double)(c0+0.5); wx[x]=1.0/(1.0+8.0*t*t*t*t*t*t); } /* lighter at window edges */
        else { fprintf(stderr,"bad w\n"); return 1; }
    }
    { ld sw=0; for(int x=0;x<n;x++) sw+=wx[x]; R2=(ld)m*m*rms*rms*sw; }   /* weighted RMS of Q <= m*rms */
    setup_ellipsoid();

    char path[600];
    snprintf(path,600,"/tmp/prime/runs/%s",runname); 
    { char cmd[700]; snprintf(cmd,700,"mkdir -p %s",path); system(cmd); }
    snprintf(path,600,"/tmp/prime/runs/%s/log.txt",runname); flog=fopen(path,"a");
    snprintf(path,600,"/tmp/prime/runs/%s/hits.txt",runname); fhits=fopen(path,"a");
    snprintf(path,600,"/tmp/prime/runs/%s/best.txt",runname); fbest=fopen(path,"a");
    snprintf(donefile,512,"/tmp/prime/runs/%s/done.txt",runname);
    snprintf(path,600,"/tmp/prime/runs/%s/params.txt",runname);
    { FILE *f=fopen(path,"w"); fprintf(f,"n=%d d=%d m=%d Bsup=%Lg rms=%Lg w=%s limit=2^%d report=%d\nM0=%llu ncrt=%d\n",n,d,m,Bsup,rms,wmode,limlog,report_k,(unsigned long long)M0,ncrt); fclose(f); }
    fprintf(flog,"start n=%d d=%d m=%d Bsup=%Lg rms=%Lg w=%s M0=%llu ncrt=%d threads=%d\n",n,d,m,Bsup,rms,wmode,(unsigned long long)M0,ncrt,nthreads); fflush(flog);
    printf("n=%d d=%d m=%d Bsup=%Lg rms=%Lg w=%s  CRT M0=%llu (%d moduli), masks for %d more\n",n,d,m,Bsup,rms,wmode,(unsigned long long)M0,ncrt,np-ncrt);
    printf("building prime bitmap up to 2^%d ...\n",limlog); fflush(stdout);
    double t0=omp_get_wtime(); build_bitmap(); printf("bitmap done in %.1fs\n",omp_get_wtime()-t0); fflush(stdout);

    /* task list: top two levels (d, d-1) */
    ld w=sqrtl(R2)/Rch[d][d]; int64_t Ld=(int64_t)ceill(-w), Hd=(int64_t)floorl(w);
    typedef struct { int64_t qd,qd1; } task_t;
    task_t *tasks=malloc(sizeof(task_t)*1000000); ntasks=0;
    for(int64_t qd=Ld;qd<=Hd;qd++){
        ld t=Rch[d][d]*qd; ld rem=R2-t*t; if(rem<0) continue;
        ld part=Rch[d-1][d]*qd; ld c=part/Rch[d-1][d-1]; ld ww=sqrtl(rem)/Rch[d-1][d-1];
        int64_t L1=(int64_t)ceill(-c-ww-1e-9L), H1=(int64_t)floorl(-c+ww+1e-9L);
        for(int64_t q1=L1;q1<=H1;q1++){ if(ntasks<1000000){ tasks[ntasks].qd=qd; tasks[ntasks].qd1=q1; ntasks++; } }
    }
    printf("q_d in [%lld,%lld], %lld tasks\n",(long long)Ld,(long long)Hd,(long long)ntasks); fflush(stdout);
    donebits=calloc(ntasks/8+1,1);
    { FILE *f=fopen(donefile,"r"); int64_t id; int64_t nd=0; if(f){ while(fscanf(f,"%lld",(long long*)&id)==1){ if(id>=0&&id<ntasks){ donebits[id>>3]|=1<<(id&7); nd++; } } fclose(f);} printf("%lld tasks already done\n",(long long)nd); }
    FILE *fdone=fopen(donefile,"a");

    omp_set_num_threads(nthreads);
    double tstart=omp_get_wtime(); g_tstart=tstart; g_lastprint=tstart; int64_t completed=0;
    #pragma omp parallel
    {
        stats_t st; memset(&st,0,sizeof st);
        #pragma omp for schedule(dynamic,1)
        for(int64_t ti=0;ti<ntasks;ti++){
            if(donebits[ti>>3]>>(ti&7)&1) continue;
            int64_t q[MAXD+1]={0}; q[d]=tasks[ti].qd; q[d-1]=tasks[ti].qd1;
            ld partial[MAXD+1]; for(int i=0;i<=d;i++) partial[i]=0;
            ld t=Rch[d][d]*q[d]; ld rem=R2-t*t;
            for(int i=0;i<d;i++) partial[i]+=Rch[i][d]*q[d];
            ld t1=Rch[d-1][d-1]*q[d-1]+partial[d-1]; rem-=t1*t1; if(rem<0) rem=0;
            for(int i=0;i<d-1;i++) partial[i]+=Rch[i][d-1]*q[d-1];
            int64_t V[MAXN];
            for(int x=0;x<n;x++){ int64_t y=x-c0; int64_t yd=1; for(int j=0;j<d-1;j++) yd*=y; V[x]=q[d-1]*yd+q[d]*yd*y; }
            if(d-2>=0) enumerate(d-2,q,partial,rem,V,&st);
            flush_stats(&st,0);
            #pragma omp critical
            { fprintf(fdone,"%lld\n",(long long)ti); fflush(fdone); completed++; 
              fprintf(flog,"task %lld done (%lld/%lld)\n",(long long)ti,(long long)completed,(long long)ntasks); fflush(flog); }
        }
        flush_stats(&st,1);
    }
    double el=omp_get_wtime()-tstart;
    fprintf(flog,"DONE [%.0fs] nodes1=%llu raw=%.3e crt=%.3e masked=%.3e full=%.3e best=%d\n",el,(unsigned long long)gst.nodes1,(double)gst.raw,(double)gst.crt_res,(double)gst.masked,(double)gst.fulltests,gst.best);
    fprintf(flog,"hist:"); for(int i=0;i<=n;i++) if(gst.hist[i]) fprintf(flog," %d:%llu",i,(unsigned long long)gst.hist[i]); fprintf(flog,"\n"); fclose(flog);
    printf("DONE [%.0fs] raw=%.3e masked=%.3e full=%.3e best=%d\n",el,(double)gst.raw,(double)gst.masked,(double)gst.fulltests,gst.best);
    printf("hist:"); for(int i=0;i<=n;i++) if(gst.hist[i]) printf(" %d:%llu",i,(unsigned long long)gst.hist[i]); printf("\n");
    return 0;
}

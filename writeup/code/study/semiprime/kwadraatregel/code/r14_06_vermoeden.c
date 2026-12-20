/* Idee 6: voor elke f>=4: bestaat b met b^2 < 2f-1, f-b en f+b priem (=> d = f - ceil(n^(1/4)) = 0)?
   Lijst uitzonderingen tot FMAX, aantal paren per f versus heuristiek, en telling puzzelrijen/makkelijke rijen. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
int main(int argc, char**argv){
    long FMAX = argc>1 ? atol(argv[1]) : 10000000L;
    long PM = FMAX + (long)sqrt(2.0*FMAX) + 10;
    unsigned char *comp = calloc(PM+1, 1); comp[0]=comp[1]=1;
    for(long i=2;i*i<=PM;i++) if(!comp[i]) for(long j=i*i;j<=PM;j+=i) comp[j]=1;
    clock_t t0=clock();
    long exc=0, excl[64], laatste[12]; int ne=0, nl=0; long maxb=0, maxbf=0;
    double sumpairs=0, sumheur=0; long cnt=0;
    /* heuristiek: aantal b in (0, sqrt(2f-1)) met juiste pariteit ~ sqrt(2f)/2, kans beide priem ~ C*(2/ln f)^2 /... gebruik eenvoudig: #kandidaten * (1/ln f)^2 * 2*C2 (Hardy-Littlewood tweelingconstante 0.66016) * 2 (pariteit) */
    long decade=10;
    for(long f=4; f<=FMAX; f++){
        long b, npairs=0, firstb=-1;
        long bmax = (long)floor(sqrt(2.0*f-1.0)); if(bmax*bmax>=2*f-1) bmax--;
        for(b=(f%2==0)?1:2; b<=bmax; b+=2){ /* f-b oneven */
            if(!comp[f-b] && !comp[f+b]){ npairs++; if(firstb<0) firstb=b; }
        }
        if(f%2==1 && f-1>=2 && !comp[f-1] && !comp[f+1] && 1 < 2*f-1){ /* b=1 met f even al gedekt; f oneven: p=f-1 even -> alleen 2 (p=2 uitgesloten: oneven priemen) */ }
        if(npairs==0){ exc++; if(ne<64) excl[ne++]=f; laatste[nl%12]=f; nl++; }
        else { if(firstb>maxb){maxb=firstb; maxbf=f;} }
        if(f>=100){ sumpairs+=npairs; double lf=log((double)f); sumheur += (bmax/2.0) * 2.0*0.66016/(lf*lf); cnt++; }
        if(f==decade || f==FMAX){ printf("  f<=%ld: uitzonderingen %ld, gemiddeld #paren %.3f, heuristiek %.3f, verhouding %.3f\n", f, exc, cnt?sumpairs/cnt:0, cnt?sumheur/cnt:0, cnt&&sumheur>0?sumpairs/sumheur:0); decade*=10; }
    }
    printf("eerste 64 uitzonderingen f (geen priempaar f±b met b^2<2f-1): "); for(int i=0;i<ne;i++) printf("%ld ", excl[i]); printf("\n");
    printf("laatste 12 uitzonderingen: "); for(int i=0;i<12 && i<nl;i++) printf("%ld ", laatste[(nl+i)%12]); printf("\n");
    printf("grootste nodige eerste b: %ld bij f=%ld (grens sqrt(2f-1)=%.1f)\n", maxb, maxbf, sqrt(2.0*maxbf-1));
    /* telling puzzelrijen: p<q oneven priem, pq<=Y; makkelijk als b^2<2f-1 */
    long Y = 2000000; /* n <= 4e12 */
    long *pr = malloc(sizeof(long)*200000); int np=0; for(long i=3;i<=Y;i+=2) if(!comp[i] && np<200000) pr[np++]=i;
    /* prefix: aantal priemen <= x via tabel? simpel: dubbele lus over p<=sqrt(Y) met binaire zoek */
    for(long y=100; y<=Y; y*=10){
        long rows=0, easy=0;
        for(int i=0;i<np && pr[i]*pr[i]<y;i++){
            long p=pr[i];
            for(int j=i+1;j<np && p*pr[j]<=y;j++){ long q=pr[j]; rows++; long f=(p+q)/2, b=(q-p)/2; if(b*b<2*f-1) easy++; }
        }
        printf("  rijen met sqrt n <= %ld: %ld, makkelijk (d=0): %ld, fractie %.4f, fractie*y^(1/4)=%.3f\n", y, rows, easy, (double)easy/rows, (double)easy/rows*pow((double)y,0.25));
    }
    printf("tijd %.1fs\n", (double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}

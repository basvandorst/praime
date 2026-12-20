/* Ronde 20, idee 9: omgekeerde Chebyshev-bias voor oneven semipriemen p<q (p,q oneven priem) tot X.
   Bit-zeef over oneven getallen; telling per (p mod l, q mod l) via één sweep met drempels X/p. Moduli 3,4,5,7,8,12. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#define NMOD 6
static const int MODS[NMOD] = {3,4,5,7,8,12};
#define MAXR 12
int main(int argc, char **argv){
    uint64_t X = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000000ULL;
    clock_t t0 = clock();
    uint64_t n_odd = X/2 + 1;                 /* oneven getallen 1,3,5,...: index i -> 2i+1 */
    uint8_t *comp = calloc(n_odd/8 + 1, 1);   /* bit = samengesteld */
    #define ISC(i) (comp[(i)>>3] & (1u<<((i)&7)))
    #define SETC(i) (comp[(i)>>3] |= (1u<<((i)&7)))
    uint64_t sq = (uint64_t)sqrt((double)X) + 1;
    for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) for (uint64_t m = n*n; m <= X; m += 2*n) SETC(m>>1);
    /* kleine priemen p <= sqrt(X) */
    int np = 0; uint64_t *P = malloc(sizeof(uint64_t) * (sq + 10));
    for (uint64_t n = 3; n <= sq; n += 2) if (!ISC(n>>1)) P[np++] = n;
    /* drempels: voor elke p: y_p = X/p (>= p). Tellingen per modulus/residu van priemen q <= y: cum[m][r]. We slaan op bij n = p (cumP) en n = y_p (cumY). */
    uint64_t (*cumP)[NMOD][MAXR] = calloc(np, sizeof(*cumP));
    uint64_t (*cumY)[NMOD][MAXR] = calloc(np, sizeof(*cumY));
    uint64_t cum[NMOD][MAXR]; memset(cum, 0, sizeof cum);
    /* sortering van de drempels: y_p daalt met p; sweep n oplopend, pointer naar kleinste nog niet voldane drempel = laatste p */
    int ip = 0;            /* volgende p waarvan cumP nog moet (p oplopend) */
    int iy = np - 1;       /* volgende drempel y_p (oplopend in y ⇔ dalend in p) */
    uint64_t totprime[NMOD][MAXR]; 
    for (uint64_t n = 3; n <= X; n += 2){
        int isp = !ISC(n>>1);
        if (isp) for (int m = 0; m < NMOD; m++) cum[m][n % MODS[m]]++;
        while (ip < np && P[ip] == n){ memcpy(cumP[ip], cum, sizeof cum); ip++; }
        while (iy >= 0 && X / P[iy] == n){ memcpy(cumY[iy], cum, sizeof cum); iy--; }
        /* drempels die op een even getal vallen: X/p even -> bij n = X/p - 1 (oneven) afgehandeld */
        while (iy >= 0 && X / P[iy] == n + 1){ memcpy(cumY[iy], cum, sizeof cum); iy--; }
    }
    memcpy(totprime, cum, sizeof cum);
    /* semipriemtelling per (rp, rq) en per restklasse van pq */
    static uint64_t pair[NMOD][MAXR][MAXR]; memset(pair, 0, sizeof pair);
    uint64_t total = 0;
    for (int i = 0; i < np; i++){
        uint64_t p = P[i];
        for (int m = 0; m < NMOD; m++){
            int rp = p % MODS[m];
            for (int r = 0; r < MODS[m]; r++){
                uint64_t c = cumY[i][m][r] - cumP[i][m][r];   /* priemen q met p < q <= X/p, q ≡ r */
                pair[m][rp][r] += c;
                if (m == 0) total += c;
            }
        }
    }
    double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("X = %llu: oneven semipriemen p<q: %llu; oneven priemen <= X: %llu; tijd %.1f s\n", (unsigned long long)X, (unsigned long long)total,
           (unsigned long long)(cum[0][0]+cum[0][1]+cum[0][2]), dt);
    for (int m = 0; m < NMOD; m++){
        int L = MODS[m];
        printf("\nmod %d\n  priemen per restklasse:", L);
        for (int r = 0; r < L; r++) if (totprime[m][r]) printf("  %d: %llu", r, (unsigned long long)totprime[m][r]);
        printf("\n  semipriemen pq per restklasse van pq:");
        uint64_t cls[MAXR]; memset(cls, 0, sizeof cls);
        for (int a = 0; a < L; a++) for (int b = 0; b < L; b++) cls[(a*b) % L] += pair[m][a][b];
        for (int r = 0; r < L; r++) if (cls[r]) printf("  %d: %llu", r, (unsigned long long)cls[r]);
        printf("\n  paren (p mod %d, q mod %d) met ggd(pq,%d)=1:", L, L, L);
        for (int a = 0; a < L; a++) for (int b = 0; b < L; b++) if (pair[m][a][b] && a && b && (L%2==0 ? (a%2 && b%2) : 1) && (L%3==0 ? (a%3 && b%3) : 1))
            printf("  (%d,%d): %llu", a, b, (unsigned long long)pair[m][a][b]);
        printf("\n");
    }
    return 0;
}

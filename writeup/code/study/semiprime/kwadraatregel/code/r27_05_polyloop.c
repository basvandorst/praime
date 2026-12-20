/* Ronde 27, idee 5: polynoomlus in C. K opeenvolgende Gray-code-polynomen per aanroep: wortelupdate, zeef, scan en resieve in C;
   alleen de kandidaten (positie, polynoomindex) gaan terug naar Python, dat per polynoom met kandidaten b, 2b en c = (b^2-kN)/a in limbs
   aanlevert en process_all (uit r23_03_resieve.c, hier meegecompileerd) aanroept. */
#include "siqs_sieve.c"
#include "r23_03_resieve.c"
/* Geeft het aantal kandidaten; *ndone = aantal verwerkte polynomen (kan < K zijn als cand_out vol raakt).
   deltas: nd arrays van F int32 achter elkaar (d_arrays[v][i]). ip_start >= 0; bij ip = 0 geen wortelupdate (r1/r2 horen al bij b_0). */
int polyloop(uint8_t *S, int L, const int32_t *primes, const uint8_t *logs, int32_t *r1, int32_t *r2, int F, int first, int M, uint8_t init,
             const int32_t *deltas, int nd, int ip_start, int K, int32_t *cand_out, int32_t *ip_out, int maxc, int *ndone,
             int16_t *mark, int rs_first, int32_t *lists, int32_t *counts, int maxper, int do_resieve)
{
    int ntot = 0; int32_t tmp[4096];
    for (int t = 0; t < K; t++) {
        int ip = ip_start + t;
        if (ip > 0) {
            int v = __builtin_ctz(ip);
            int sign = ((ip >> (v + 1)) & 1) ? 1 : -1;
            update_roots(r1, r2, deltas + (size_t)v * F, primes, F, sign);
        }
        sieve_block(S, L, primes, logs, r1, r2, F, first, M, init);
        int nc = scan_block(S, L, tmp, 4096);
        if (ntot + nc > maxc) { *ndone = t; return ntot; }   /* polynoom ip opnieuw doen in de volgende aanroep: wortels staan al op ip -> aanroeper geeft ip_start = ip en K zonder update... */
        if (do_resieve && nc) resieve(tmp, nc, mark, L, primes, r1, r2, F, rs_first, M, lists + (size_t)ntot * maxper, counts + ntot, maxper);
        for (int k = 0; k < nc; k++) { cand_out[ntot + k] = tmp[k]; ip_out[ntot + k] = ip; }
        ntot += nc;
    }
    *ndone = K; return ntot;
}

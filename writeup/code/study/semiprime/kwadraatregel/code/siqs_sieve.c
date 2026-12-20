/* SIQS zeefkern: byte-zeef over [-M, M), kandidaatscan, treffer-detectie, Gray-code wortelupdate.
   Alle bignum-werk gebeurt in Python; hier alleen 32-bit rekenwerk. */
#include <stdint.h>
#include <string.h>

/* Zeef: S heeft lengte len = 2M. Positie j hoort bij x = j - M. x ≡ r (mod p) <=> j ≡ r + M (mod p).
   init: beginwaarde van elke byte (128 - drempel), zodat 'som >= drempel' <=> hoogste bit gezet.
   Priemen met r1 < 0 worden overgeslagen (p = 2, p | a). */
void sieve_block(uint8_t *S, int len, const int32_t *primes, const uint8_t *logs,
                 const int32_t *r1, const int32_t *r2, int nprimes, int first, int M, uint8_t init)
{
    memset(S, init, (size_t)len);
    for (int i = first; i < nprimes; i++) {
        int32_t p = primes[i];
        if (r1[i] < 0) continue;
        uint8_t lp = logs[i];
        int32_t s1 = (int32_t)(((int64_t)r1[i] + M) % p);
        int32_t s2 = (int32_t)(((int64_t)r2[i] + M) % p);
        uint8_t *end = S + len;
        for (uint8_t *q = S + s1; q < end; q += p) *q += lp;
        if (s2 != s1) for (uint8_t *q = S + s2; q < end; q += p) *q += lp;
    }
}

/* Scan: posities j met hoogste bit gezet (som >= drempel). Woordsgewijs. */
int scan_block(const uint8_t *S, int len, int32_t *out, int maxout)
{
    int n = 0;
    const uint64_t *W = (const uint64_t *)S;
    int nw = len / 8;
    for (int w = 0; w < nw; w++) {
        if (W[w] & 0x8080808080808080ULL) {
            for (int k = 0; k < 8; k++) {
                int j = w * 8 + k;
                if (S[j] & 0x80) { if (n < maxout) out[n++] = j; else return n; }
            }
        }
    }
    for (int j = nw * 8; j < len; j++) if (S[j] & 0x80) { if (n < maxout) out[n++] = j; else return n; }
    return n;
}

/* Treffers: welke factorbasispriemen delen Q(x) op positie j (x ≡ r1 of r2 mod p). */
int hits(int j, const int32_t *primes, const int32_t *r1, const int32_t *r2, int nprimes, int M, int32_t *out, int maxout)
{
    int n = 0;
    int64_t x = (int64_t)j - M;
    for (int i = 0; i < nprimes; i++) {
        if (r1[i] < 0) continue;
        int32_t p = primes[i];
        int32_t xm = (int32_t)(x % p); if (xm < 0) xm += p;
        if (xm == r1[i] || xm == r2[i]) { if (n < maxout) out[n++] = i; else return n; }
    }
    return n;
}

/* Gray-code: r <- r - sign*delta (mod p). */
void update_roots(int32_t *r1, int32_t *r2, const int32_t *delta, const int32_t *primes, int nprimes, int sign)
{
    for (int i = 0; i < nprimes; i++) {
        if (r1[i] < 0) continue;
        int32_t p = primes[i];
        int64_t d = (int64_t)sign * delta[i];
        int64_t a = ((int64_t)r1[i] - d) % p; if (a < 0) a += p;
        int64_t b = ((int64_t)r2[i] - d) % p; if (b < 0) b += p;
        r1[i] = (int32_t)a; r2[i] = (int32_t)b;
    }
}

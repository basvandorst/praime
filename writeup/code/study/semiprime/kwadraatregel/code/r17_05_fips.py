"""Ronde 17, idee 5: FIPS 186-eis |p-q| > 2^(nlen/2-100) en de Fermat-aanval in puzzelcoördinaten."""
import math
out = []
out.append('Ronde 17, idee 5: Fermat-aanval in het wild, vertaald naar b = |p-q|/2 en d = b^2/(2 sqrt N) hyperboolstappen.')
out.append('FIPS 186-4 B.3.3 stap 5.4 / FIPS 186-5 A.1.3 stap 5.5: |p - q| > 2^(nlen/2 - 100). Met p, q ~ 2^(nlen/2) (sqrt N ~ 2^(nlen/2)):')
for nlen in (2048, 3072, 4096):
    half = nlen // 2
    log2_b = half - 101            # b = |p-q|/2 > 2^(nlen/2-101)
    log2_d = 2 * log2_b - (half + 1)   # d = b^2 / (2 sqrt N), sqrt N < 2^(nlen/2)  -> ondergrens
    out.append('  nlen = %d: b > 2^%d, d > 2^%d = 10^%.0f hyperboolstappen gegarandeerd (rho ~ 2^%d, dus de eis houdt Fermat ver boven rho).' % (nlen, log2_b, log2_d, log2_d * math.log10(2), half // 2))
out.append('Interpretatie: de FIPS-eis is precies "d >= 2^(nlen/2 - 203)": de hyperbool mag niet beter zijn dan 2^-203 van de proefdelingskosten; de kans dat willekeurige priemen de eis schenden is 2^-97 (Go-broncommentaar).')
out.append('')
out.append('Boeck (fermatattack.secvuln.info, slides.hboeck.de/talk-fermat): 2048-bit sleutels, 100 Fermat-ronden breken |p-q| tot 2^517; eerste ronde volstaat tot 2^514.')
for diff_bits, rounds in ((514, 1), (517, 100)):
    # 1024-bit priemen: 2^1023 <= sqrt N < 2^1024; |p-q| uniform tot 2^diff_bits -> typisch 2^(diff_bits-1)
    worst = 2.0 ** (2 * (diff_bits - 1) - 1 - 1023)          # grootste |p-q|, kleinste sqrt N
    typ = 2.0 ** (2 * (diff_bits - 2) - 1 - 1023.5)          # typische |p-q| = 2^(diff_bits-1)
    out.append('  |p-q| tot 2^%d: b tot 2^%d, d = b^2/(2 sqrt N) hoogstens %.0f en typisch %.1f ronden -> Boeck: %d ronde(n). Klopt.' % (diff_bits, diff_bits - 1, worst, typ, rounds))
out.append('  Aanvalssleutels: opeenvolgende priemen (q = volgende priem na p), |p-q| "in de duizenden of minder" -> b ~ 2^10..2^12, d = b^2/(2 sqrt N) ~ 2^-1000: altijd d = 0, f = ceil(sqrt N) in stap 1.')
out.append('  Vuistregel van Boeck "bovenste helft van de bits gelijk" = onze fasegrens d <= 1 <=> b^2 <= 2 sqrt N <=> log2 b <= nlen/4 + 1/2: voor nlen = 2048 is dat b <= 2^512.5, |p-q| <= 2^513.5, tegen gemeten 2^514 (eerste ronde) en 2^517 (100 ronden; elke extra bit in |p-q| verviervoudigt d).')
out.append('Bronnen: https://fermatattack.secvuln.info/ (FAQ: 100 ronden tot 2^517, eerste ronde tot 2^514, CVE-2022-26320, Rambus Safezone), https://slides.hboeck.de/talk-fermat/ (aantallen), https://eprint.iacr.org/2023/026 (paper, PDF achter Cloudflare niet opgehaald), FIPS-eis via Go-broncode crypto/internal/fips140/rsa/keygen.go ("Step 5.5 requires checking that |p - q| > 2^(nlen/2 - 100)", kans op falen 2^-97) en OpenSSL rsa_sp800_56b_gen.c (FIPS 186-4 B.3.6); NIST-PDF zelf niet geparset (geen pdftotext).')
out.append('Aantallen (slides): 155 zelfondertekende TLS-certificaten (Fujifilm-printers, Rapid7-scans), 17 publiek vertrouwde certificaten uit CT-logs (2 bevestigd Canon), 4 PGP-testsleutels, 0 SSH, 0 DNSSEC; alle TLS-sleutels waren "neighboring primes"; CVE-2022-26320; module: Rambus Safezone Basic Crypto Module; alle certificaten van 2020 of later.')
s = '\n'.join(out); print(s); open('../results/r17_05.txt', 'w').write(s + '\n')

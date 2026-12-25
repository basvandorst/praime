# gapH127 H-B: spectra of V - mean, P, Mix over consecutive Y (chunks hb_*.json), coherence, lines.
import json, glob, numpy as np, math
chunks = sorted(glob.glob('hb_*_512.json'), key=lambda f: int(f.split('_')[1]))
Y = []; V = []; B = []; P = []; M = []
for f in chunks:
    d = json.load(open(f)); Y += d['Y']; V += d['V']; B += d['B']; P += d['P']; M += d['M']
Y = np.array(Y); V = np.array(V, float); B = np.array(B, float); P = np.array(P); M = np.array(M); n = len(Y)
assert np.all(np.diff(Y) == 1)
dV = V - V.mean(); dM = M - M.mean(); dP = P - P.mean(); dB = B - B.mean()
print(f"n={n} Y0={Y[0]} sd V={dV.std():.2f} rms P={np.sqrt(np.mean(P**2)):.2f} sd M={dM.std():.2f} corr(V,P)={np.corrcoef(dV,dP)[0,1]:.3f} corr(P,M)={np.corrcoef(dP,dM)[0,1]:.3f} slope M on P={np.cov(dP,dM)[0,1]/np.var(dP,ddof=1):.3f} corr(P,B)={np.corrcoef(dP,dB)[0,1]:.3f} corr(V,B)={np.corrcoef(dV,dB)[0,1]:.3f}")
# lag-1 autocorrelations and increments
print("lag1 autocorr V %.3f P %.3f M %.3f" % tuple(float(np.corrcoef(a[:-1], a[1:])[0, 1]) for a in (dV, dP, dM)))
w = np.hanning(n); norm = (w ** 2).sum()
def spec(a): return np.abs(np.fft.rfft(a * w)) ** 2 / norm
SV, SP, SM, SB = spec(dV), spec(dP), spec(dM), spec(dB)
freqs = np.fft.rfftfreq(n); per = 1 / np.maximum(freqs, 1e-12)
# band shares
bands = [(170, 300), (300, 500), (500, 1000), (1000, 2048), (2048, 1e9)]
print("band(period)  share V   share P   share M   share B")
for lo, hi in bands:
    m = (per >= lo) & (per < hi)
    print(f"{lo:>6}-{hi if hi < 1e9 else 'inf':<6}  {SV[m].sum()/SV[1:].sum():.3f}    {SP[m].sum()/SP[1:].sum():.3f}    {SM[m].sum()/SM[1:].sum():.3f}    {SB[m].sum()/SB[1:].sum():.3f}")
# the 8 strongest lines of P: power of V there vs local noise floor of V (median of +-20 bins excluding +-2)
idx = np.argsort(SP)[::-1]; top = [i for i in idx if i >= 3][:8]
print("top P lines: bin, period, S_P, S_V, V local median, S_V/S_P, S_V/median")
rat_p = []; rat_m = []
for i in top:
    lo, hi = max(3, i - 20), min(len(SV), i + 21); nb = [j for j in range(lo, hi) if abs(j - i) > 2]
    med = float(np.median(SV[nb])); rat_p.append(SV[i] / SP[i]); rat_m.append(SV[i] / med)
    # nearest depth period sqrt(Y/n): n = Y / per^2
    print(f"  {i:4d} {per[i]:8.1f} {SP[i]:9.1f} {SV[i]:9.1f} {med:9.1f} {SV[i]/SP[i]:6.2f} {SV[i]/med:6.2f}   n~{Y[0]/per[i]**2:.0f}")
print("mean S_V/S_P at P lines %.3f ; mean S_V/local median %.3f" % (np.mean(rat_p), np.mean(rat_m)))
# same for M: is M's spectrum = P's at the lines (anti-phase)?  cross-spectrum phase at top lines
FP = np.fft.rfft(dP * w); FM = np.fft.rfft(dM * w); FV = np.fft.rfft(dV * w)
ph = [float(np.angle(FM[i] / FP[i]) / math.pi) for i in top]; amp = [float(abs(FM[i]) / abs(FP[i])) for i in top]
print("M/P at top lines: |ratio| ", np.round(amp, 2), " phase/pi ", np.round(ph, 2))
# Welch coherence per band (8 segments of 256 with 50% overlap)
L = 256; step = 128; segs = range(0, n - L + 1, step); ww = np.hanning(L)
Svv = 0; Spp = 0; Svp = 0
for s in segs:
    a = np.fft.rfft(dV[s:s + L] * ww); b = np.fft.rfft(dP[s:s + L] * ww)
    Svv = Svv + np.abs(a) ** 2; Spp = Spp + np.abs(b) ** 2; Svp = Svp + a * np.conj(b)
coh = np.abs(Svp) ** 2 / (Svv * Spp); fr = np.fft.rfftfreq(L); pr = 1 / np.maximum(fr, 1e-12)
print("Welch coherence V-P by band (expected noise level ~ 1/nseg = %.2f):" % (1 / len(list(segs))))
for lo, hi in [(170, 300), (300, 500), (500, 1000), (1000, 1e9)]:
    m = (pr >= lo) & (pr < hi) & (fr > 0); print(f"  {lo}-{hi if hi < 1e9 else 'inf'}: {coh[m].mean():.3f} ({m.sum()} bins)")
# low-frequency power of V before/after regressing out P
beta = np.cov(dP, dV)[0, 1] / np.var(dP, ddof=1); R = dV - beta * dP; SR = spec(R)
m = per >= 1000
print("slope V on P %.3f ; low-freq (period>=1000) power ratio after/before regressing out P: %.3f ; total var ratio %.3f" % (beta, SR[m].sum() / SV[m].sum(), R.var() / dV.var()))
json.dump(dict(n=int(n), Y0=int(Y[0]), sdV=float(dV.std()), rmsP=float(np.sqrt(np.mean(P**2))), sdM=float(dM.std()), corrVP=float(np.corrcoef(dV, dP)[0, 1]),
               slopeMP=float(np.cov(dP, dM)[0, 1] / np.var(dP, ddof=1)), corrPB=float(np.corrcoef(dP, dB)[0, 1]),
               bands=[(lo, hi, float(SV[(per >= lo) & (per < hi)].sum() / SV[1:].sum()), float(SP[(per >= lo) & (per < hi)].sum() / SP[1:].sum())) for lo, hi in bands],
               top_lines=[dict(bin=int(i), period=float(per[i]), SP=float(SP[i]), SV=float(SV[i])) for i in top],
               mean_SV_over_SP=float(np.mean(rat_p)), mean_SV_over_median=float(np.mean(rat_m)), MP_amp=amp, MP_phase=ph,
               lowfreq_ratio_after_regress=float(SR[m].sum() / SV[m].sum())), open('fft_summary.json', 'w'), indent=1)

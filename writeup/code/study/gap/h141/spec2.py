# gapH141 supplementary (unregistered): depth-band lines (bins >= 4, periods 300-700) of R and the power of Q there; R-regressed-out check.
import json, numpy as np
d = json.load(open("spectrum_1e8.json")); V = np.array(d["V"]); R = np.array(d["R"]); P = np.array(d["P"])
n = len(V); w = np.hanning(n); fr = np.fft.rfftfreq(n)
def spec(a): return np.abs(np.fft.rfft((a - a.mean()) * w)) ** 2
Q = (V - V.mean()) - (R - R.mean()); SV, SR, SQ = spec(V), spec(R), spec(Q)
def locmed(S, i, h=10):
    idx = [j for j in range(max(4, i - h), min(len(S), i + h + 1)) if j != i]; return float(np.median(S[idx]))
band = np.where((fr >= 1 / 700) & (fr <= 1 / 300))[0]
top = band[np.argsort(SR[band])[::-1][:3]]
for i in top:
    print(f"bin {i} period {1/fr[i]:.0f}: SR/med {SR[i]/locmed(SR,i):.1f} SV/med {SV[i]/locmed(SV,i):.1f} SQ/med {SQ[i]/locmed(SQ,i):.2f} SQ/SR {SQ[i]/SR[i]:.3f}")
# Q after regressing R out (to remove the -0.25 correlation): does the depth band drop further?
b = np.polyfit(R - R.mean(), Q, 1)[0]; Q2 = Q - b * (R - R.mean()); SQ2 = spec(Q2)
sel = (fr > 1 / 1000) & (fr < 1 / 300)
print("regress-out slope", round(b, 3), "; Q power share in depth band (300-1000) relative to V:", round(float(SQ[sel].sum() / SV[sel].sum()), 3), "after regress-out:", round(float(SQ2[sel].sum() / SV[sel].sum()), 3))
print("power split of Q: low(>1000)", round(float(SQ[(fr > 0) & (fr < 1/1000)].sum() / SQ[1:].sum()), 3), "depth(300-1000)", round(float(SQ[sel].sum() / SQ[1:].sum()), 3), "high(<300)", round(float(SQ[fr > 1/300].sum() / SQ[1:].sum()), 3))
print("same split of V:  low", round(float(SV[(fr > 0) & (fr < 1/1000)].sum() / SV[1:].sum()), 3), "depth", round(float(SV[sel].sum() / SV[1:].sum()), 3), "high", round(float(SV[fr > 1/300].sum() / SV[1:].sum()), 3))

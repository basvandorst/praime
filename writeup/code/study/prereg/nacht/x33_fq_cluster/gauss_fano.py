"""Gaussian-spectrum prediction of the pair-count variance from the HL mean power, per conductor class.

For an additive character psi of conductor m: F = F_lead + F_fl, |F_lead|^2 = P_lead = b N tail2 mu(m)^2/phi(m)^2 (trivial
character), <|F_fl|^2> = P_0 - P_lead. If F_fl is circular Gaussian, sum_a <(P - P_0)^2> = sum_a P_0^2 - Phi(m) P_lead^2 exactly.
So Fano_G(class d) = [sum_psi P_0^2 / N - sum_m Phi(m) P_lead(m)^2 / N] / Z, from the f4 (sum P0^2/N per class) and s2 (types:
#m, Phi, pR/(bN)) tables. Compare with the measured Fano sum E^2 / Z per class and with the HL side (Fano + phi_0)."""
import re, sys, glob
import os; D = os.path.dirname(os.path.abspath(__file__)) + "/"

def parse_f4(q, n):
    L = open(D + f"f4_{q}_{n}.txt").read().split("\n")
    hdr = dict(re.findall(r"(\w+) ([\d.e+-]+)", L[0]))
    N = int(float(hdr["N"])); I = int(float(hdr["I"])); b = float(hdr["base"]); Z = float(hdr["sumbS"])
    cls = {}
    for ln in L:
        m = re.match(r"\s+(\d+)\s+(\d+)\s+([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)", ln)
        if m:
            d = int(m.group(1)); cls[d] = dict(count=int(m.group(2)), sumPz2_N=float(m.group(5)), sumP2_N=float(m.group(6)), sumP02_N=float(m.group(7)))
    phi = None
    for ln in L:
        m = re.search(r"phi ([+-][\d.]+)", ln)
        if m: phi = float(m.group(1))
    return N, I, b, Z, cls, phi

def parse_s2(q, n):
    L = open(D + f"s2_{q}_{n}.txt").read().split("\n")
    hdr = dict(re.findall(r"(\w+) ([\d.e+-]+)", L[0]))
    N = int(float(hdr["N"])); b = float(hdr["b"]); tail2 = float(hdr["tail2"])
    types = []
    for ln in L:
        m = re.match(r"\s+(\d+)\s+(\([^\s]+\))\s+(\d+)\s+(\d+)\s+([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+|nan)\s+", ln)
        if m:
            types.append(dict(d=int(m.group(1)), type=m.group(2), nm=int(m.group(3)), Phi=int(m.group(4)),
                              p=float(m.group(5)), p0=float(m.group(6)), pR=float(m.group(7)) if m.group(7) != "nan" else 0.0))
    return N, b, tail2, types

for q, n in [(3, 7), (3, 9), (3, 11), (5, 6), (5, 7)]:
    try:
        N, I, b, Z, cls, phi = parse_f4(q, n); N2, b2, tail2, types = parse_s2(q, n)
    except FileNotFoundError as e:
        print("missing", e); continue
    bN = b * N
    lead = {}
    for t in types:
        lead[t["d"]] = lead.get(t["d"], 0.0) + t["nm"] * t["Phi"] * (t["pR"] * bN) ** 2
    print(f"\n== ({q},{n}) N={N} I={I} Z={Z:.6g} phi={phi}")
    print("  d   #psi   Fano_meas   Fano_G    Fano_G0(no lead subtr)   ratio meas/G")
    tot_m = tot_g = tot_g0 = 0.0
    for d in sorted(cls):
        if d == 0: continue
        c = cls[d]
        fm = c["sumPz2_N"] / Z
        fg0 = c["sumP02_N"] / Z
        fg = (c["sumP02_N"] - lead.get(d, 0.0) / N) / Z
        tot_m += fm; tot_g += fg; tot_g0 += fg0
        print(f"  {d:2d} {c['count']:7d}  {fm:+.5f}   {fg:+.5f}   {fg0:+.5f}   {fm/fg if fg else float('nan'):.3f}")
    print(f"  total        {tot_m:+.5f}   {tot_g:+.5f}   {tot_g0:+.5f}   HL side = Fano+phi = {tot_m + phi:+.5f}   Fano_G - Fano = {tot_g - tot_m:+.5f}")

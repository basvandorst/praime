#!/usr/bin/env python3
"""gapH126 referee, item 2: rerun the h122 decomposition on ten Y of our own near 1e8 (step 1237) and report
mu_model/law, variance shares of P and Mix; plus a grid-resolution check (NTH 512 vs 2048) at 1e6.
"""
import sys, math, json, importlib.util, numpy as np
spec = importlib.util.spec_from_file_location('md', sys.argv[1]); md = importlib.util.module_from_spec(spec); spec.loader.exec_module(md)
mode = sys.argv[2]
if mode == 'grid':
    Y = 10**6 + 7
    for nth in (512, 2048):
        md.NTH = nth; md.TH = (np.arange(nth) + 0.5) / nth
        o = md.run(Y, 30.0)
        print(f"NTH={nth}: V_true={o['V_true']} V_model={o['V_model']} mu_model={o['mu_model']:.2f} P={o['P']:.2f} Mix={o['Mix']:.2f} law={o['law']:.1f}")
else:
    Y0 = 10**8 + 537; step = 1237; res = []
    for i in range(10):
        o = md.run(Y0 + i*step, 30.0); res.append(o)
        print(f"Y={o['Y']} V={o['V_true']} Vm={o['V_model']} mu={o['mu_model']:.1f} P={o['P']:.1f} Mix={o['Mix']:.1f} hull-E={o['hull_not_E']} E-hull={o['E_not_hull']}", flush=True)
    V = np.array([r['V_true'] for r in res], float); mu = np.array([r['mu_model'] for r in res]); P = np.array([r['P'] for r in res]); M = np.array([r['Mix'] for r in res]); Vm = np.array([r['V_model'] for r in res], float)
    T = 1e8 ** (1/6); devm = Vm - mu; dev = V - mu
    print(f"mu/law={mu.mean()/np.mean([r['law'] for r in res]):.3f}; sd(V-mu)={dev.std(ddof=1):.1f} ({dev.std(ddof=1)/T:.2f}T) sd P={P.std(ddof=1):.1f} sd Mix={M.std(ddof=1):.1f}; shares P={P.var(ddof=1)/devm.var(ddof=1):.2f} Mix={M.var(ddof=1)/devm.var(ddof=1):.2f} 2cov={2*np.cov(P,M)[0,1]/devm.var(ddof=1):.2f}; check P+Mix+mu=Vm: max|{np.abs(mu+P+M-Vm).max():.2e}|")
    json.dump(res, open('ref_mix_1e8.json', 'w'))

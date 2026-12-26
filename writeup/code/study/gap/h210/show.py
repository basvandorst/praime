import json, sys
d = json.load(open(sys.argv[1]))
print("Y0=%g X=%d n=%g eta=%.4f K0_top=%.2f mu=%.2f (law %.2f) L=%.1f" % (
    d["Y0"], d["X"], d["n"], d["eta"], d["K0_top"], d["mu_exact"], d["mu_law"], d["L_pred"]))
for r in d["rows"]:
    print("  m=%9d blocks=%5d  v=%.4f %s" % (r["m"], r["blocks"], r["v_mean"],
          ("+- %.4f" % r["v_sd"]) if r["v_sd"] else ""))
print("  v_full=%.4f" % d["v_full"])

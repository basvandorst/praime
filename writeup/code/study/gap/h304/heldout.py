import sys, json
sys.path.insert(0, ".")
from main import run
Y = 4836291750643
r = run(Y, npieces=200, nrecon=20)
json.dump(r, open("heldout.json", "w"), indent=1)
print("HELD OUT Y=%d n=%d table=%s phi=%+.4f inter=%d P3fail=%d P4fail=%d"
      % (r["Y"], r["n"], r["table"], r["phi"], r["inter_total"], r["p3_fail"], r["p4_fail"]))
f = r["first_piece"]
print("  band median |S|/l=%.5f  first piece |S|/l=%.5f (%.2fx)  cheap-pred hit=%.3f"
      % (r["band_median_absS_over_l"], f["ratio"], f["times_band_median"],
         r["p5_cheap_predictor_hit_rate"]))

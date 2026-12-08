import sys, warnings, re, gzip, io
import numpy as np, pandas as pd, kudirect
warnings.simplefilter("ignore")
sys.argv = ["x", sys.argv[1], "/tmp/claude-0/s/225041398788/scratchpad/run/tmp_out"]
src = open("geo_cold.py").read().split("KW = dict(")[0]          # reuse the loading part only
exec(src)
mt = meta[meta.tissue == "Shoots"]
names = [("CBF1", "COR15A"), ("CBF1", "KIN1"), ("CBF1", "COR47"), ("CBF2", "COR47"), ("ZAT12", "COR15A")]
A = L.loc[[probe_of[a] for a, _ in names], mt.index]; B = L.loc[[probe_of[b] for _, b in names], mt.index]
A.index = [f"A{i}" for i in range(len(names))]; B.index = [f"B{i}" for i in range(len(names))]
pairs = pd.DataFrame({"a": A.index, "b": B.index})
for rule in ("threshold", "penalty"):
    o = kudirect.test_order_between_layers(A, B, mt, pairs, "treatment", control="Control", intervention="Cold",
                                           time_col="hour", seed=0, draw_rule=rule)
    o.index = [f"{a}->{b}" for a, b in names]
    cols = ["change_point_a", "change_point_a_lo", "change_point_a_hi", "change_point_b", "change_point_b_lo",
            "change_point_b_hi", "b_minus_a", "b_minus_a_lo", "b_minus_a_hi", "b_later_p", "layer_order_call"]
    print(f"draw_rule={rule}"); print(o[cols].round(4).to_string())
r = kudirect.test_intervention(L[mt.index], mt, "treatment", control="Control", intervention="Cold", time_col="hour", seed=0)
print(r.loc[[probe_of[n] for n in ["CBF1", "CBF2", "COR47", "KIN1", "COR15A"]],
            ["divergence_change_point", "divergence_change_point_lo", "divergence_change_point_hi", "first_difference_time"]]
      .set_axis(["CBF1", "CBF2", "COR47", "KIN1", "COR15A"]).to_string())
print("mean log2 by hour (Cold - Control), shoots:")
diff = (L[mt.index].T.groupby([mt.treatment, mt.hour]).mean().T)
d = diff["Cold"] - diff["Control"]
print(d.loc[[probe_of[n] for n in ["CBF1", "CBF2", "COR47", "KIN1", "COR15A"]]].set_axis(["CBF1", "CBF2", "COR47", "KIN1", "COR15A"]).round(2).to_string())

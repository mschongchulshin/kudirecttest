import sys, warnings
import numpy as np, pandas as pd, kudirect
warnings.simplefilter("ignore")
# 1) the README simulation (taxa responds 2 days after rna)
def sim_layer(name, animals, delay, seed):
    rng = np.random.default_rng(seed)
    days = np.repeat(np.arange(1, 8), 6)
    group = np.tile(["Low", "Low", "Low", "High", "High", "High"], 7)
    ids = [f"{name}_{a}" for a in animals]
    L = pd.DataFrame(rng.normal(size=(40, len(ids))), index=[f"f{i}" for i in range(40)], columns=ids)
    L.loc[L.index[:30], np.array(ids)[(group == "High") & (days >= 2 + delay)]] += 4.0
    return L, pd.DataFrame({"day": days, "group": group, "animal": [str(a) for a in animals]}, index=ids)
animals = list(range(42))
J, meta_j = kudirect.join_layers({"rna": sim_layer("rna", animals, 0, 1), "taxa": sim_layer("taxa", animals, 2, 2)},
                                 id_col="animal", check_cols=["group", "day"])
layer = J.attrs["layer"]
A, B = J[[layer[i] == "rna" for i in J.index]], J[[layer[i] == "taxa" for i in J.index]]
pairs = pd.DataFrame({"a": [f"rna:f{i}" for i in range(6)], "b": [f"taxa:f{i}" for i in range(6)]})
o = kudirect.test_order_between_layers(A, B, meta_j, pairs, "group", control="Low", intervention="High", time_col="day", n_boot=500)
cols = ["change_point_a", "change_point_a_lo", "change_point_a_hi", "change_point_b", "change_point_b_lo", "change_point_b_hi",
        "b_minus_a", "b_minus_a_lo", "b_minus_a_hi", "layer_order_call"]
print("README simulation (true change: rna between day 1 and 2, taxa between day 3 and 4; true lag 2):")
print(o[cols].to_string(index=False))
out = (o.b_minus_a < o.b_minus_a_lo) | (o.b_minus_a > o.b_minus_a_hi)
print("estimate outside its interval:", int(out.sum()), "of", len(o))
for rule in ("penalty",):
    o2 = kudirect.test_order_between_layers(A, B, meta_j, pairs, "group", control="Low", intervention="High", time_col="day",
                                            n_boot=500, draw_rule=rule)
    out2 = (o2.b_minus_a < o2.b_minus_a_lo) | (o2.b_minus_a > o2.b_minus_a_hi)
    print(f"draw_rule={rule}: estimate outside interval {int(out2.sum())} of {len(o2)};",
          o2[["b_minus_a", "b_minus_a_lo", "b_minus_a_hi", "layer_order_call"]].drop_duplicates().to_string(index=False))

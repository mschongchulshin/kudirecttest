import sys, warnings
import numpy as np, pandas as pd, kudirect
warnings.simplefilter("ignore")
sys.argv = ["x", sys.argv[1], "/tmp/claude-0/s/225041398788/scratchpad/run/tmp_out"]
exec(open("geo_cold.py").read().split("KW = dict(")[0])
def summarize(o, label):
    t = o[o.layer_order_call.ne("not tested")]
    est = t.b_minus_a
    out = ((est < t.b_minus_a_lo) | (est > t.b_minus_a_hi)) & est.notna()
    oa = ((t.change_point_a < t.change_point_a_lo) | (t.change_point_a > t.change_point_a_hi)) & t.change_point_a.notna()
    ob = ((t.change_point_b < t.change_point_b_lo) | (t.change_point_b > t.change_point_b_hi)) & t.change_point_b.notna()
    contra = ((t.layer_order_call == "B later") & (est < 0)) | ((t.layer_order_call == "B earlier") & (est > 0))
    print(f"  {label}: tested {len(t)}, outside A {int(oa.sum())} B {int(ob.sum())} B-A {int(out.sum())}, NaN {int(est.isna().sum())}, "
          f"sign against call {int(contra.sum())}, calls {t.layer_order_call.value_counts().to_dict()}")
# GEO 16 pairs, shoots and roots
for tissue in ("Shoots", "Roots"):
    mt = meta[meta.tissue == tissue]
    An, Bn = ["CBF1", "CBF2", "CBF3", "ZAT12"], ["COR15A", "RD29A", "KIN1", "COR47"]
    A = L.loc[[probe_of[n] for n in An], mt.index]; B = L.loc[[probe_of[n] for n in Bn], mt.index]
    A.index = [f"A_{i}" for i in A.index]; B.index = [f"B_{i}" for i in B.index]
    pairs = pd.DataFrame([(f"A_{probe_of[a]}", f"B_{probe_of[b]}") for a in An for b in Bn], columns=["a", "b"])
    for rule in ("threshold", "penalty"):
        o = kudirect.test_order_between_layers(A, B, mt, pairs, "treatment", control="Control", intervention="Cold",
                                               time_col="hour", seed=0, draw_rule=rule)
        summarize(o, f"GEO {tissue} draw_rule={rule}")
# uneven simulation: 60 pairs, A steps at 1 h, B rises slowly
rng = np.random.default_rng(11)
times = [0.5, 1, 3, 6, 12, 24]
m = pd.DataFrame([(g, t, r) for g in ("ref", "alt") for t in times for r in range(3)], columns=["group", "day", "rep"])
m.index = [f"s{i}" for i in range(len(m))]
A = pd.DataFrame(rng.normal(0, .3, (200, len(m))), index=[f"a{i}" for i in range(200)], columns=m.index)
B = pd.DataFrame(rng.normal(0, .3, (200, len(m))), index=[f"b{i}" for i in range(200)], columns=m.index)
alt, t = (m.group == "alt").to_numpy(), m.day.to_numpy()
for k in range(60):
    A.iloc[k] += rng.uniform(1.5, 4) * alt * (t >= 1)
    B.iloc[k] += alt * np.clip((t - rng.choice([0.5, 1, 3])) * rng.uniform(.15, .5), 0, 8)
pairs = pd.DataFrame({"a": [f"a{k}" for k in range(60)], "b": [f"b{k}" for k in range(60)]})
for rule in ("threshold", "penalty"):
    o = kudirect.test_order_between_layers(A, B, m, pairs, "group", control="ref", intervention="alt", time_col="day",
                                           seed=0, draw_rule=rule)
    summarize(o, f"uneven sim draw_rule={rule}")

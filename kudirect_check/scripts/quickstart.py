import sys, time
import numpy as np, pandas as pd, kudirect
R = sys.argv[1]
print("kudirect", getattr(kudirect, "__version__", "?"), "pandas", pd.__version__, "numpy", np.__version__)
t=time.time()
X = pd.read_csv(f"{R}/example/example_matrix.tsv", sep="\t", index_col=0).drop(columns="geneSymbol")
meta = pd.read_csv(f"{R}/example/example_meta.tsv", sep="\t").set_index("sample_id")
meta = meta[meta["genotype"] == "KO"]
X = X[meta.index]
res = kudirect.test_intervention(X, meta, "dose_str", control="Low", intervention="High", time_col="day")
calls = kudirect.calls(res)
print(calls.head().to_string())
print(calls["divergence_call"].value_counts())
print("validate:", kudirect.validate_calls(res))
print("t=%.1fs"%(time.time()-t)); t=time.time()

X2 = pd.read_csv(f"{R}/example/example_matrix.tsv", sep="\t", index_col=0).drop(columns="geneSymbol")
meta2 = pd.read_csv(f"{R}/example/example_meta.tsv", sep="\t").set_index("sample_id")
res2 = kudirect.test_second_intervention(X2[meta2.index], meta2, group_col="dose_str", second_col="genotype",
                                         control="Low", intervention="High",
                                         second_control="WT", second_intervention="KO", n_perm=0)
print(kudirect.calls(res2).head().to_string())
print(kudirect.calls(res2)["difference_changed_call"].value_counts())
print("validate2:", kudirect.validate_calls(res2))
print("t=%.1fs"%(time.time()-t)); t=time.time()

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
res_j = kudirect.test_intervention(J, meta_j, "group", control="Low", intervention="High", time_col="day")
lag = kudirect.test_lag_between_layers(res_j, reference_layer="rna")
print(lag[["layer", "lag", "lag_lo", "lag_hi", "lag_q", "lag_call"]].to_string())
layer = J.attrs["layer"]
A, B = J[[layer[i] == "rna" for i in J.index]], J[[layer[i] == "taxa" for i in J.index]]
pairs = pd.DataFrame({"a": [f"rna:f{i}" for i in range(6)], "b": [f"taxa:f{i}" for i in range(6)]})
order = kudirect.test_order_between_layers(A, B, meta_j, pairs, "group", control="Low", intervention="High",
                                           time_col="day", n_boot=500)
print(kudirect.calls(order)["layer_order_call"].value_counts().to_string())
print("t=%.1fs"%(time.time()-t))

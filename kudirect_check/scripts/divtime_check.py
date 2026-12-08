import warnings
import numpy as np, pandas as pd, kudirect
warnings.simplefilter("ignore")
def sim(n_rep, effect, start_day, n_feat=300, n_true=60, seed=0, days=range(1, 8)):
    rng = np.random.default_rng(seed)
    rows = [(d, g, r) for d in days for g in ("C", "T") for r in range(n_rep)]
    meta = pd.DataFrame(rows, columns=["day", "group", "rep"]); meta.index = [f"s{i}" for i in range(len(meta))]
    X = pd.DataFrame(rng.normal(size=(n_feat, len(meta))), index=[f"f{i}" for i in range(n_feat)], columns=meta.index)
    hit = ((meta.group == "T") & (meta.day >= start_day)).to_numpy()
    X.iloc[:n_true, hit] += effect
    return X, meta
for n_rep in (3, 6, 10):
    for effect in (2.0, 4.0):
        X, meta = sim(n_rep, effect, start_day=4)
        r = kudirect.test_intervention(X, meta, "group", control="C", intervention="T", time_col="day")
        tr = r.iloc[:60]
        dt = tr.divergence_time_call.value_counts().to_dict()
        ot = tr.onset_time_call.value_counts().to_dict()
        fp = int(r.iloc[60:].divergence_call.eq("divergence").sum())
        print(f"reps={n_rep:2d} effect={effect}: true features divergence={int(tr.divergence_call.eq('divergence').sum())}/60, "
              f"null FP={fp}/240 | divergence_time {dt} | onset_time {ot}")
        if n_rep == 10 and effect == 4.0:
            cols = [c for c in r.columns if c.startswith("divergence_time") or c.startswith("divergence_change_point")]
            print(r.iloc[:3][cols].T.to_string())

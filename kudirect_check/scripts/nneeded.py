import sys, warnings, time
import numpy as np, pandas as pd, kudirect
warnings.simplefilter("ignore")
sys.argv = ["x", sys.argv[1], "/tmp/claude-0/s/225041398788/scratchpad/run/tmp_out"]
exec(open("geo_cold.py").read().split("KW = dict(")[0])
mt = meta[meta.tissue == "Shoots"]
t0 = time.time()
r = kudirect.test_intervention(L[mt.index], mt, "treatment", control="Control", intervention="Cold", time_col="hour",
                               seed=0, n_needed=True)
print(f"n_needed run: {time.time() - t0:.0f}s")
names = ["CBF1", "CBF2", "CBF3", "ZAT12", "COR15A", "RD29A", "KIN1", "COR47"]
cols = ["divergence_time_call", "divergence_time_n_needed", "divergence_time_n_needed_reason",
        "onset_time_call", "onset_time_n_needed", "onset_time_n_needed_reason"]
cols = [c for c in cols if c in r.columns]
x = r.loc[[probe_of[n] for n in names], cols]; x.index = names
print(x.to_string())
dv = r[r.divergence_call.eq("divergence")]
print("divergence_time_n_needed over diverging probes:", dv.divergence_time_n_needed.describe().round(1).to_dict())

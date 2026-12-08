"""kuDIRECT on GEO AtGenExpress cold stress (GSE5621) vs control (GSE5620), Arabidopsis shoots and roots.

Usage: python geo_cold.py GEO_DIR OUT_DIR
"""
import gzip, io, re, sys, time, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import kudirect

GEO, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)


def read_series(path):
    meta_lines, table = {}, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        in_table = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                table.append(line)
            elif line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession"):
                k, *v = line.rstrip("\n").split("\t")
                meta_lines[k] = [x.strip('"') for x in v]
    X = pd.read_csv(io.StringIO("".join(table)), sep="\t", index_col=0)
    m = pd.DataFrame({"title": meta_lines["!Sample_title"]}, index=meta_lines["!Sample_geo_accession"])
    return X, m


def parse(title):
    # AtGen_6-1111_Cold(4°C)-Shoots-0.5h_Rep1 / AtGen_6-0011_Control-Shoots-0h_Rep1
    mo = re.match(r"AtGen_[^_]+_(?P<trt>[A-Za-z]+)[^-]*-(?P<tissue>Shoots|Roots)-(?P<h>[\d.]+)h_Rep(?P<rep>\d)", title)
    return mo.group("trt"), mo.group("tissue"), float(mo.group("h")), "R" + mo.group("rep")


frames, metas = [], []
for g in ("GSE5620", "GSE5621"):
    X, m = read_series(GEO / f"{g}_series_matrix.txt.gz")
    m[["treatment", "tissue", "hour", "rep"]] = [parse(t) for t in m.title]
    m["series"] = g
    frames.append(X); metas.append(m)
X = pd.concat(frames, axis=1)
meta = pd.concat(metas)
X = X.loc[~X.index.str.startswith("AFFX")]
print("raw:", X.shape, "treatments:", meta.treatment.value_counts().to_dict())

# design: the time points both groups share
shared = sorted(set(meta.hour[meta.treatment == "Cold"]) & set(meta.hour[meta.treatment == "Control"]))
meta = meta[meta.hour.isin(shared)].copy()
print("shared hours:", shared)
print(meta.groupby(["tissue", "treatment", "hour"]).size().unstack("hour").to_string())

# log2 of MAS5 signal; drop probes that never exceed 2^6 = 64 in the analysed arrays
L = np.log2(X[meta.index].clip(lower=1.0))
print("array medians (log2):", L.median().round(2).describe()[["min", "50%", "max"]].to_dict())
keep = L.max(axis=1) >= 6
L = L.loc[keep]
print("probes kept:", int(keep.sum()), "of", len(keep))

# probe -> AGI / symbol from GPL198
txt = (GEO / "GPL198.txt").read_text(encoding="utf-8", errors="replace")
txt = txt.split("!platform_table_begin\n", 1)[1].split("!platform_table_end", 1)[0]
ann = pd.read_csv(io.StringIO(txt), sep="\t", index_col=0, low_memory=False)
sym = ann["Gene Symbol"].reindex(L.index)
agi = ann["AGI"].reindex(L.index)
MARKERS = {"CBF1": "AT4G25490", "CBF2": "AT4G25470", "CBF3": "AT4G25480", "ZAT12": "AT5G59820", "ZAT10": "AT1G27730",
           "COR15A": "AT2G42540", "COR15B": "AT2G42530", "RD29A": "AT5G52310", "KIN1": "AT5G15960",
           "COR47": "AT1G20440", "ERD10": "AT1G20450", "GolS3": "AT1G09350"}
probe_of = {}
for name, a in MARKERS.items():
    hits = agi.index[agi.fillna("").str.upper().str.split(" /// ").apply(lambda s: a in s)]
    if len(hits):
        probe_of[name] = hits[0]
print("marker probes:", probe_of)

KW = dict(time_col="hour", warn_first_time_point=True, seed=0)
SHOW = ["divergence_call", "difference_time_call", "pre_existing_call", "divergence_time_call", "onset_time_call",
        "onset_divergence_order_call", "difference_persistence_call", "response_persistence_call"]
results, summary = {}, []
for tissue in ("Shoots", "Roots"):
    mt = meta[meta.tissue == tissue]
    t0 = time.time()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = kudirect.test_intervention(L[mt.index], mt, "treatment", control="Control", intervention="Cold", **KW)
    dt = time.time() - t0
    bad = kudirect.validate_calls(r)
    results[tissue] = r
    c = kudirect.calls(r)
    c.insert(0, "symbol", sym.reindex(c.index).values)
    c.to_csv(OUT / f"calls_{tissue}.tsv", sep="\t")
    r.to_csv(OUT / f"result_{tissue}.tsv.gz", sep="\t")
    print(f"\n===== {tissue}: {len(r)} probes, {dt:.1f}s, invalid calls: {len(bad)}, warnings: "
          f"{sorted({f'{x.category.__name__}: {str(x.message)[:160]}' for x in w})}")
    for col in SHOW:
        print(" ", col, c[col].astype(str).str.replace(r"(difference at|began in) .*", r"\1 ...", regex=True)
              .value_counts().to_dict())
    print(f"  markers ({tissue}):")
    mk = c.loc[[p for p in probe_of.values()], ["symbol"] + SHOW[:5] + ["difference_persistence_call"]]
    mk.index = [f"{n} ({p})" for n, p in probe_of.items()]
    extra = r.loc[list(probe_of.values()), ["divergence_change_point", "half_peak_time", "max_abs_difference",
                                             "difference_direction"]]
    extra.index = mk.index
    print(pd.concat([mk.drop(columns="symbol"), extra.round(2)], axis=1).to_string())

# null check: swap one replicate between groups at every time point -> both "groups" mix control and cold
print("\n===== null check (replicate R1 swapped between groups at every hour)")
for tissue in ("Shoots", "Roots"):
    mt = meta[meta.tissue == tissue].copy()
    swap = mt.rep.eq("R1")
    mt["mock"] = np.where(swap, np.where(mt.treatment == "Cold", "Control", "Cold"), mt.treatment)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rn = kudirect.test_intervention(L[mt.index], mt, "mock", control="Control", intervention="Cold", **KW)
    print(f"  {tissue}: divergence {int(rn.divergence_call.eq('divergence').sum())} of {len(rn)}; "
          f"pre-existing {int(rn.pre_existing_call.eq('pre-existing').sum())}")

# effect modification: does the tissue change the cold - control difference?
print("\n===== effect modification: (Cold - Control) in Roots vs in Shoots")
t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    r2 = kudirect.test_second_intervention(L[meta.index], meta, "treatment", "tissue", control="Control",
                                           intervention="Cold", second_control="Shoots", second_intervention="Roots",
                                           time_col="hour", n_perm=0, seed=0)
c2 = kudirect.calls(r2)
c2.insert(0, "symbol", sym.reindex(c2.index).values)
c2.to_csv(OUT / "calls_tissue_effect_modification.tsv", sep="\t")
print(f"  {time.time() - t0:.1f}s, invalid calls: {len(kudirect.validate_calls(r2))}, warnings: "
      f"{sorted({f'{x.category.__name__}: {str(x.message)[:160]}' for x in w})}")
for col in ["difference_changed_call", "changed_difference_time_call", "peak_time_call", "size_changed_call"]:
    print(" ", col, c2[col].astype(str).str.replace(r"changed difference at .*", "changed difference at ...", regex=True)
          .value_counts().to_dict())
mk2 = c2.loc[list(probe_of.values())]
mk2.index = list(probe_of)
print(mk2.drop(columns="symbol").to_string())

# order of two features: does the COR gene's difference begin later than its CBF regulator's? (shoots)
print("\n===== order between features (A = CBF/ZAT regulators, B = COR targets), shoots")
mt = meta[meta.tissue == "Shoots"]
A_names, B_names = ["CBF1", "CBF2", "CBF3", "ZAT12"], ["COR15A", "RD29A", "KIN1", "COR47"]
A = L.loc[[probe_of[n] for n in A_names if n in probe_of], mt.index]
B = L.loc[[probe_of[n] for n in B_names if n in probe_of], mt.index]
A.index = [f"A_{i}" for i in A.index]; B.index = [f"B_{i}" for i in B.index]
pairs = pd.DataFrame([(f"A_{probe_of[a]}", f"B_{probe_of[b]}", a, b) for a in A_names for b in B_names
                      if a in probe_of and b in probe_of], columns=["a", "b", "a_name", "b_name"])
t0 = time.time()
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always")
    o = kudirect.test_order_between_layers(A, B, mt, pairs[["a", "b"]], "treatment", control="Control",
                                           intervention="Cold", time_col="hour", seed=0)
print(f"  {time.time() - t0:.1f}s, invalid calls: {len(kudirect.validate_calls(o))}, warnings: "
      f"{sorted({f'{x.category.__name__}: {str(x.message)[:160]}' for x in w})}")
cols = [c for c in ["layer_order_call", "b_minus_a", "b_minus_a_lo", "b_minus_a_hi", "layer_order_q", "layer_order_reason"]
        if c in o.columns]
show = pd.concat([pairs[["a_name", "b_name"]].reset_index(drop=True), o[cols].reset_index(drop=True)], axis=1)
print(show.round(3).to_string(index=False))
show.to_csv(OUT / "order_CBF_vs_COR_shoots.tsv", sep="\t", index=False)
print("\ndone")

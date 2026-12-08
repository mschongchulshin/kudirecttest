"""Compare the layer-order sheets of the tutorial workbook between two kuDIRECT versions.

Usage: python compare_influenza_order.py OLD.xlsx NEW.xlsx
"""
import sys
import numpy as np
import pandas as pd

old_path, new_path = sys.argv[1], sys.argv[2]
sheets = [s for s in pd.ExcelFile(new_path).sheet_names if s.startswith("layer order")]
for s in sheets:
    o = pd.read_excel(old_path, sheet_name=s, index_col=0)
    n = pd.read_excel(new_path, sheet_name=s, index_col=0)
    assert (o.index == n.index).all() and list(o.columns) == list(n.columns), s
    changed = [c for c in o.columns if not o[c].astype(str).equals(n[c].astype(str))]
    tested = n.layer_order_call.ne("not tested")
    line = [f"{s}: {len(n)} pairs, {int(tested.sum())} tested; changed columns: {changed}"]
    for tag, d in (("0.9.7", o), ("0.9.8", n)):
        t = d[tested]
        est, lo, hi = t.b_minus_a, t.b_minus_a_lo, t.b_minus_a_hi
        out = ((est < lo) | (est > hi)) & est.notna()
        contra = ((t.layer_order_call == "B later") & (est < 0)) | ((t.layer_order_call == "B earlier") & (est > 0))
        line.append(f"   {tag}: estimate outside interval {int(out.sum())}, NaN estimate {int(est.isna().sum())} "
                    f"(A {int(t.change_point_a.isna().sum())}, B {int(t.change_point_b.isna().sum())}), "
                    f"inf estimate {int(np.isinf(est).sum())}, sign against call {int(contra.sum())}")
    sig = n.layer_order_call.isin(["B later", "B earlier", "same sampling interval"])
    line.append(f"   significant pairs {int(sig.sum())}: estimates equal in both versions: "
                f"{bool(o.loc[sig, 'b_minus_a'].astype(str).equals(n.loc[sig, 'b_minus_a'].astype(str)))}")
    if "layer_order_reason" in n.columns:
        nan_tested = tested & n.b_minus_a.isna()
        line.append(f"   reason given for tested pairs with NaN estimate: "
                    f"{n.loc[nan_tested, 'layer_order_reason'].fillna('').astype(str).value_counts().to_dict()}")
    print("\n".join(line))

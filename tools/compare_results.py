"""Compare two result trees table by table (code v7): byte identity, shape, and the largest numeric difference per column.
Usage: python tools/compare_results.py <old_dir> <new_dir> <out.tsv> [<old_dir2> <new_dir2> ...]  (pairs after out.tsv are extra roots)
"""
import sys, os, hashlib
import numpy as np, pandas as pd

def tables(root):
    for dp, _, fs in os.walk(root):
        for f in fs:
            if f.endswith((".tsv", ".csv", ".tsv.gz", ".txt", ".tex", ".json")): yield os.path.relpath(os.path.join(dp, f), root)

def read(p):
    sep = "," if p.endswith(".csv") else "\t"
    return pd.read_csv(p, sep=sep, low_memory=False)

pairs = [(sys.argv[1], sys.argv[2])] + list(zip(sys.argv[4::2], sys.argv[5::2])); out = sys.argv[3]; rows = []
for old, new in pairs:
    for rel in sorted(set(tables(old)) & set(tables(new))):
        a, b = os.path.join(old, rel), os.path.join(new, rel)
        ident = hashlib.sha256(open(a, "rb").read()).digest() == hashlib.sha256(open(b, "rb").read()).digest()
        r = dict(old_root=old, new_root=new, file=rel, identical=ident, shape_old="", shape_new="", n_numeric_cols=0,
                 max_abs_diff=0.0, max_rel_diff=0.0, worst_column="", rows_changed=0)
        if not ident and rel.endswith((".tsv", ".csv", ".tsv.gz")):
            try:
                A, B = read(a), read(b); r.update(shape_old=str(A.shape), shape_new=str(B.shape))
                if A.shape == B.shape and list(A.columns) == list(B.columns):
                    num = [c for c in A.columns if pd.api.types.is_numeric_dtype(A[c]) and pd.api.types.is_numeric_dtype(B[c])]
                    oth = [c for c in A.columns if c not in num]
                    r["n_numeric_cols"] = len(num)
                    if num:
                        d = (A[num] - B[num]).abs(); rel_ = d / A[num].abs().where(A[num].abs() > 1e-12)
                        mx = d.max(); r.update(max_abs_diff=float(mx.max()), worst_column=str(mx.idxmax()), max_rel_diff=float(np.nanmax(rel_.values)) if rel_.notna().any().any() else 0.0)
                        r["rows_changed"] = int((d > 1e-9).any(axis=1).sum())
                    if oth:
                        neq = (A[oth].astype(str) != B[oth].astype(str)).any(axis=1)
                        r["rows_changed"] = max(r["rows_changed"], int(neq.sum()))
                        if neq.any() and not r["worst_column"]: r["worst_column"] = "non-numeric"
                else:
                    r["worst_column"] = "shape or columns differ"
            except Exception as e:
                r["worst_column"] = f"unreadable: {e.__class__.__name__}"
        elif not ident:
            r["worst_column"] = "text differs"
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(out, sep="\t", index=False)
print(f"{len(R)} common files; identical {int(R.identical.sum())}; differing {int((~R.identical).sum())}")
print(R[~R.identical][["file", "shape_old", "shape_new", "max_abs_diff", "max_rel_diff", "worst_column", "rows_changed"]].to_string(index=False))
